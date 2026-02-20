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

from .bblab_lib import HLAInterpretationRow, pair_exons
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

    def assign_run_to_worker(self, run: Run):
        async_to_sync(self.channel_layer.send)(
            "hla_worker",
            {
                "type": "start_run",
                "session_id": self.session.id,
                "run_id": run.id,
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
                        self.send_json({"status": "run_still_in_progress"})
                        return
                    # Having reached here, we know that the run is complete.
                    self.run.delete()

                # Load up the database, then send a message to the worker to get
                # started.
                self.run: Run = Run(
                    session=self.scope["session"],
                    mode=received.instruction(),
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

                sequences: list[HLASequence]
                unmatched: dict[EXON_NAME, dict[str, Seq | MutableSeq | None]]]
                sequences, unmatched = pair_exons(
                    Bio.SeqIO.parse(StringIO(received.input_fasta), "fasta"),
                    received.locus,
                    loaded_standards.standards[received.locus][example_standard_names[received.locus]],
                )

                for unmatched_seq in sorted(unmatched[received.locus].keys()):
                    self.run.unmatched_sequences.create(name=unmatched_seq)

                self.interpretations: list[Interpretation] = []
                for idx, input_seq in enumerate(sequences):
                    self.interpretations.append(
                        self.run.interpretations.create(
                            index=idx,
                            name=input_seq.name,
                            status="pending",
                            exon2=input_seq.two,
                            intron=input_seq.intron,
                            exon3=input_seq.three,
                            locus=received.locus,
                        )
                    )

            # Report back the unmatched sequences:
            self.send_json({"status": "starting job"})

            # Kick off the job:
            self.assign_run_to_worker(self.run)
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
            self.send_json({"status": "run_cancelled"})
            return

        # FIXME add handling for the case where the run is cancelled; what
        # do we report back in that case?

        if self.run.mode == self.run.SINGLE_SEQUENCE:
            current_interp: Interpretation = self.run.interpretations.first()

            if current_interp.status == Interpretation.RUNNING:
                self.send_json(
                    {
                        "status": "single_sequence_run_in_progress",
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
                        "status": "single_sequence_run_completed",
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
                        "status": "interpretation_failed",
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
            status: str = f"batch_interpretation_{completed_or_running}"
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
# - cancel
# - start_interpretation
# - continue

class StartInterpretationEvent(BaseModel):
    session_id: int
    interpretation_id: int
    mismatch_tolerance: int = 0


class HLAToolWorkerConsumer(SyncConsumer):

    def start_interpretation(self, event) -> None:
        params: StartInterpretationEvent = StartInterpretationEvent.model_validate(event)

        self.session: Session = Session.get(params.session_id)
        self.interpretation: Interpretation = Interpretation.get(params.interpretation_id)
        self.interpretation.worker_channel_name = self.channel_name
        self.interpretation.save()

        self.controllers_group_name: str = HLAToolConsumer.channel_group_name(
            self.session
        )

        self.curr_step: int = 0

        self.hla_alg: HLAAlgorithm = HLAAlgorithm()  # FIXME we need to customize this

        locus: HLA_LOCUS = cast(HLA_LOCUS, self.interpretation.locus)
        self.sequence: HLASequence = HLASequence(
            two=nuc2bin(self.interpretation.exon2),
            intron=nuc2bin(self.interpretation.intron),
            three=nuc2bin(self.interpretation.exon3),
            name=self.interpretation.name,
            locus=locus,
        )

        self.matching_standards: list[HLAStandardMatch] = self.hla_alg.get_matching_standards(
            self.sequence.sequence_for_interpretation,
            self.hla_alg.hla_standards[locus],  # FIXME do we want to tweak the mismatch threshold here?
        )

        self.alg_stepper: Generator[MatchingAllelePair, None, None] = (
            self.hla_alg.combine_standards_stepper(
                self.matching_standards,
                self.sequence.sequence_for_interpretation,
                params.mismatch_tolerance
            )
        )

        # Signal back to the caller that we're starting:
        async_to_sync(self.channel_layer.group_send)(
            self.controllers_group_name,
            {
                "type": "hla_controllers.worker_started_run",
                "worker_channel_name": self.channel_name,
            }
        )

        self.interpretation.status = self.interpretation.RUNNING
        self.interpretation.start_time = datetime.now()
        self.interpretation.save()

        for match_details in self.alg_stepper:
            # Check that the job wasn't cancelled:
            try:
                self.interpretation.refresh_from_db()
            except Interpretation.DoesNotExist:  # maybe the session closed
                raise StopConsumer()

            self.interpretation.matching_allele_pairs.create(
                allele_1=match_details.allele_1,
                allele_2=match_details.allele_2,
                sequence=bin2nuc(match_details.standard_bin),
            )

            if self.interpretation.run.cancelled:
                self.interpretation.status = self.interpretation.STOPPED
                self.interpretation.end_time = datetime.now()
                self.interpretation.save()
                raise StopConsumer()

            else:
                # Signal back to the controllers that we've got a result:
                async_to_sync(self.channel_layer.group_send)(
                    HLAToolConsumer.channel_group_name(self.session),
                    {"type": "hla_controllers.progress_reported"}
                )

        # Job is actually finished; do the bookkeeping.
        self.interpretation.status = Interpretation.COMPLETE
        self.interpretation.end_time = datetime.now()
        self.interpretation.save()

        # Signal back to the caller that the interpretation is done:
        async_to_sync(self.channel_layer.group_send)(
            self.controllers_group_name,
            {"type": "hla_controllers.progress_reported"}
        )
