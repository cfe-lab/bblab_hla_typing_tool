import json
from datetime import datetime
from io import StringIO
from typing import Generator, Iterable, Literal, Optional, Self, cast

import Bio
from asgiref.sync import async_to_sync
from Bio.Seq import MutableSeq, Seq
from channels.consumer import SyncConsumer
from channels.exceptions import StopConsumer
from channels.generic.websocket import WebsocketConsumer

from django.contrib.sessions.models import Session
from django.db import transaction

from hla_algorithm.hla_algorithm import HLAAlgorithm, LoadedStandards
from hla_algorithm.models import (
    HLAInterpretation,
    HLASequence,
    HLAStandard,
    HLAStandardMatch,
    MatchingAllelePair,
)
from hla_algorithm.utils import HLA_LOCUS, EXON_NAME, bin2nuc, nuc2bin
from pydantic import BaseModel, model_validator

from .bblab_lib import HLAInterpretationRow, PairExonsResult, pair_exons
from .models import Interpretation, DbMatchingAllelePair, Run

# A message that we want to send through the websocket from the frontend can be:
# - start a batch job
# - start a single-sequence job
# - check that a worker has picked up the job?
# - cancel the job
# Also there might be:
# - a disconnection (i.e. the tab was closed or something)

# The messages coming back from the websocket can be:
# - acknowledged, starting job
# - there has been a status update
# - something has gone wrong (?)


JOB_INSTRUCTION_TYPE = Literal["batch", "single_sequence", "cancel"]


class HLAJobInstruction(BaseModel):
    instruction: JOB_INSTRUCTION_TYPE
    locus: Optional[HLA_LOCUS] = None
    mismatches: Optional[int] = None
    input_fasta: Optional[str] = None

    @model_validator(mode="after")
    def check_instructions_complete(self) -> Self:
        if (
            self.instruction in ("batch", "single_sequence")
            and (self.locus is None or self.mismatches is None or self.input_fasta is None)
        ):
            raise ValueError("Locus, mismatch tolerance, and sequences must all be specified")
        return self


class HLAToolConsumer(WebsocketConsumer):

    @staticmethod
    def channel_group_name(session: Session) -> str:
        return f"hla_tool_{session.id}"

    def get_run_and_report_status(self):
        """
        Attach to the existing run to this session if there is one.

        :param self: Description
        """
        try:
            self.run = Run.objects.get(session=self.session)
            self.report_status()
        except Run.DoesNotExist:
            pass

    def connect(self):
        self.accept()
        self.session: Session = self.scope["session"]
        async_to_sync(self.channel_layer.group_add)(
            self.channel_group_name(self.session),
            self.channel_name,
        )

        # Check for an existing run attached to this session, e.g. if this
        # is a second tab/window opened, or if the user has navigated away
        # and then back:
        self.run: Optional[Run] = None
        self.get_run_and_report_status()

    def disconnect(self, close_code):
        async_to_sync(self.channel_layer.group_discard)(
            self.channel_group_name(self.session),
            self.channel_name,
        )

    def create_run(
        self,
        session: Session,
        job_instruction: HLAJobInstruction,
    ) -> Run:
        """
        Create a Run in the database for a worker to fill in.

        Note that this does not run as a transaction; rather, the calling
        function should wrap it if desired.
        """
        self.run: Run = Run(
            session=self.scope["session"],
            mode=job_instruction.instruction,
        )
        self.run.save()

        # FIXME we should make this configurable
        loaded_standards: LoadedStandards = (
            HLAAlgorithm.load_default_hla_standards()
        )
        example_standard_names: dict[HLA_LOCUS, str] = {
            "A": sorted(loaded_standards.standards["A"].keys())[0],
            "B": sorted(loaded_standards.standards["B"].keys())[0],
            "C": sorted(loaded_standards.standards["C"].keys())[0],
        }

        result: PairExonsResult = pair_exons(
            Bio.SeqIO.parse(StringIO(job_instruction.input_fasta), "fasta"),
            job_instruction.locus,
            loaded_standards.standards[job_instruction.locus][example_standard_names[job_instruction.locus]],
        )

        for unmatched_exon2 in sorted(result.unmatched_exon2.keys()):
            self.run.unmatched_exon2s.create(name=unmatched_exon2)
        for unmatched_exon3 in sorted(result.unmatched_exon3.keys()):
            self.run.unmatched_exon3s.create(name=unmatched_exon3)
        for bad_length_sample_name, sequence_length in result.bad_length:
            self.run.bad_length_samples.create(
                name=bad_length_sample_name,
                sequence_length=sequence_length,
            )
        for sample_with_invalid_bases in result.invalid_bases:
            self.run.samples_with_invalid_bases.create(
                name=sample_with_invalid_bases
            )

        for idx, input_seq in enumerate(result.matched_sequences):
            self.run.interpretations.create(
                index=idx,
                name=input_seq.name,
                status="pending",
                exon2=input_seq.two,
                intron=input_seq.intron,
                exon3=input_seq.three,
                locus=job_instruction.locus,
            )

        return self.run

    def assign_run_to_worker(self) -> None:
        async_to_sync(self.channel_layer.send)(
            "hla_worker",
            {
                "type": "process_run",
                "session_id": self.session.id,
                "run_id": self.run.id,
            },
        )

    def receive(self, text_data):
        received: HLAJobInstruction = HLAJobInstruction.model_validate(
            json.loads(text_data)
        )

        if received.instruction == "cancel":
            if self.run is None:
                pass
            else:
                run_cancelled: bool = False
                with transaction.atomic():
                    try:
                        self.run.refresh_from_db()
                    except Run.DoesNotExist:
                        pass
                    if not self.run.is_complete() and not self.run.cancelled:
                        run_cancelled = True
                        self.run.cancelled = True
                        self.run.save()

                if run_cancelled:
                    async_to_sync(self.channel_layer.group_send)(
                        self.channel_group_name(self.session),
                        {"type": "hla_controllers.run_cancelled"},
                    )

        elif received.instruction in ("batch", "single_sequence"):
            with transaction.atomic():
                if self.run is not None:
                    try:
                        self.run.refresh_from_db()
                    except Run.DoesNotExist:
                        pass
                    if not self.run.cancelled and not self.run.is_complete():
                        self.send_json({"status": "run still in progress"})
                        return
                    # Having reached here, we know that the run is complete.
                    self.run.delete()

                # This populates self.run and self.interpretations.
                self.create_run(self.scope["session"], received)

            # Kick off the job:
            self.send_json({"status": "starting job"})
            self.assign_run_to_worker()
            async_to_sync(self.channel_layer.group_send)(
                self.channel_group_name(self.session),
                {"type": "hla_controllers.run_started"},
            )

    def run_started(self, event) -> None:
        self.get_run_and_report_status()

    def run_cancelled(self, event) -> None:
        self.run.refresh_from_db()
        self.send_json({"status": "run cancelled"})

    def worker_started_run(self, event) -> None:
        # Information we expect back from the worker:
        # - the worker's channel name
        self.worker_channel_name = event["worker_channel_name"]

        # Note: if this message is dropped, we can just confirm it by checking
        # that the interpretation is now running.
        self.send_json({"status": "job started"})

    def report_status(self):
        """
        Report the current status of the Run to the websocket.
        """
        try:
            self.run.refresh_from_db()
        except Run.DoesNotExist:
            self.run = None
            self.send_json({"status": "run cancelled"})
            return

        # FIXME add handling for the case where the run is cancelled; what
        # do we report back in that case?

        if self.run.mode == self.run.SINGLE_SEQUENCE:
            current_interp: Interpretation = self.run.interpretations.first()

            if current_interp.status == Interpretation.RUNNING:
                self.send_json(
                    {
                        "status": "single sequence run in progress",
                        "matches": [
                            {
                                "allele_1": map.allele_1,
                                "allele_2": map.allele_2,
                                "sequence": map.sequence,
                                "mismatches": [
                                    mm.model_dump() for mm in map.mismatches.all()
                                ],
                                "time_found": map.found_at,
                            }
                            for map in current_interp.matching_allele_pairs.all()
                        ],
                        "start_time": current_interp.start_time,
                    }
                )
            elif current_interp.status == Interpretation.COMPLETE:
                self.send_json(
                    {
                        "status": "single sequence run completed",
                        "result": HLAInterpretationRow.summary_row(
                            current_interp.build_interpretation()
                        ).model_dump(),
                        "start_time": current_interp.start_time,
                        "end_time": current_interp.end_time,
                    }
                )
            elif current_interp.status == Interpretation.FAILED:
                self.send_json(
                    {
                        "status": "interpretation failed",
                    }  # do we have any other details that we could send?  maybe pack it into the event
                )
            else:  # cancelled or pending
                pass

        else:  # this is a batch job
            completed_interpretations: list[Interpretation] = []
            failed_interpretations: list[Interpretation] = []
            running_interpretations: list[Interpretation] = []
            pending_interpretations: list[Interpretation] = []

            # FIXME add handling for stopped interpretations
            for interp in self.run.interpretations.order_by("index"):
                if interp.status == Interpretation.COMPLETE:
                    completed_interpretations.append(interp)
                elif interp.status == Interpretation.FAILED:
                    failed_interpretations.append(interp)
                elif interp.status == Interpretation.RUNNING:
                    running_interpretations.append(interp)
                elif interp.status == Interpretation.PENDING:
                    pending_interpretations.append(interp)

            completed_or_running: str = "completed"
            if len(running_interpretations) + len(pending_interpretations) > 0:
                completed_or_running = "running"
            status: str = f"batch interpretation {completed_or_running}"
            self.send_json(
                {
                    "status": status,
                    "currently_running": [
                        {
                            "name": interp.name,
                            "start_time": interp.start_time,
                        }
                        for interp in running_interpretations
                    ],
                    "completed_results": [
                        {
                            "result": HLAInterpretationRow.summary_row(
                                interp.build_interpretation()
                            ).model_dump(),
                            "start_time": interp.start_time,
                            "end_time": interp.end_time,
                        }
                        for interp in completed_interpretations
                    ],
                    "failed_results": [
                        {
                            "name": interp.name,
                            "start_time": interp.start_time,
                            "end_time": interp.end_time,
                        }
                        for interp in failed_interpretations
                    ],
                    "pending_results": [interp.name for interp in pending_interpretations],
                    "unmatched_sequences": sorted(ums.name for ums in self.run.unmatched_sequences.all()),
                }
            )

    def progress_reported(self, event):
        """
        Report (from the worker) that something has happened.

        This may be:
        - a matching allele pair was found;
        - the interpretation has completed; or
        - a failure.
        Details will be fetched from the database.
        """
        self.report_status()


# Types of messages the worker might get:
# - process_run

class StartRunEvent(BaseModel):
    session_id: int
    run_id: int
    mismatch_tolerance: int = 0


class HLAToolWorkerConsumer(SyncConsumer):

    def process_run(self, event) -> None:
        params: StartRunEvent = StartRunEvent.model_validate(event)

        self.session: Session = Session.get(params.session_id)

        self.run: Run = Run.get(params.run_id)
        self.run.worker_channel_name = self.channel_name
        self.run.save()

        self.interpretation: Interpretation = Interpretation.get(params.interpretation_id)

        self.controllers_group_name: str = HLAToolConsumer.channel_group_name(
            self.session
        )

        self.hla_alg: HLAAlgorithm = HLAAlgorithm()  # FIXME we need to customize this

        for interp in self.run.interpretations.order_by("index"):
            self.perform_interpretation(interp, params.mismatch_tolerance)

    def perform_interpretation(
        self,
        interpretation: Interpretation,
        mismatch_tolerance: int,
    ):
        # Signal back to the caller that we're starting:
        async_to_sync(self.channel_layer.group_send)(
            self.controllers_group_name,
            {
                "type": "hla_controllers.worker_started_run",
                "worker_channel_name": self.channel_name,
            }
        )

        interpretation.status = Interpretation.RUNNING
        interpretation.start_time = datetime.now()
        interpretation.save()

        locus: HLA_LOCUS = cast(HLA_LOCUS, interpretation.locus)
        sequence: HLASequence = HLASequence(
            two=nuc2bin(interpretation.exon2),
            intron=nuc2bin(interpretation.intron),
            three=nuc2bin(interpretation.exon3),
            name=interpretation.name,
            locus=locus,
        )

        matching_standards: list[HLAStandardMatch] = self.hla_alg.get_matching_standards(
            sequence.sequence_for_interpretation,
            self.hla_alg.hla_standards[locus],  # FIXME do we want to tweak the mismatch threshold here?
        )
        # If there are no matching standards, finish the interpretation.
        if len(matching_standards) == 0:
            interpretation.status = Interpretation.NO_MATCHING_STANDARDS
            interpretation.end_time = datetime.now()
            interpretation.save()

            async_to_sync(self.channel_layer.group_send)(
                self.controllers_group_name,
                {"type": "hla_controllers.progress_reported"}
            )
            raise StopConsumer()

        alg_stepper: Generator[MatchingAllelePair, None, None] = (
            self.hla_alg.combine_standards_stepper(
                matching_standards,
                sequence.sequence_for_interpretation,
                params.mismatch_tolerance
            )
        )

        for match_details in alg_stepper:
            # Check that the job wasn't cancelled:
            try:
                interpretation.refresh_from_db()
            except Interpretation.DoesNotExist:  # maybe the session closed
                raise StopConsumer()

            interpretation.matching_allele_pairs.create(
                allele_1=match_details.allele_1,
                allele_2=match_details.allele_2,
                sequence=bin2nuc(match_details.standard_bin),
            )

            if self.run.cancelled:
                interpretation.status = interpretation.STOPPED
                interpretation.end_time = datetime.now()
                interpretation.save()
                raise StopConsumer()

            else:
                # Signal back to the controllers that we've got a result:
                async_to_sync(self.channel_layer.group_send)(
                    HLAToolConsumer.channel_group_name(self.session),
                    {"type": "hla_controllers.progress_reported"}
                )

        # Job is actually finished; do the bookkeeping.
        interpretation.status = Interpretation.COMPLETE
        interpretation.end_time = datetime.now()
        interpretation.save()

        # Signal back to the caller that the interpretation is done:
        async_to_sync(self.channel_layer.group_send)(
            self.controllers_group_name,
            {"type": "hla_controllers.progress_reported"}
        )
