import json
import logging
from datetime import UTC, datetime
from io import StringIO
from typing import Generator, Literal, Optional, Self, cast

import Bio
from asgiref.sync import async_to_sync
from channels.consumer import SyncConsumer
from channels.generic.websocket import JsonWebsocketConsumer
from django.contrib.sessions.models import Session
from django.db import transaction
from hla_algorithm.hla_algorithm import HLAAlgorithm, LoadedStandards
from hla_algorithm.models import (
    HLASequence,
    HLAStandardMatch,
    MatchingAllelePair,
)
from hla_algorithm.utils import HLA_LOCUS, bin2nuc, nuc2bin
from pydantic import BaseModel, model_validator

from .models import DbMatchingAllelePair, HLAAlleleList, Interpretation, Run
from .utils import PairExonsResult, pair_exons

logger = logging.getLogger(__name__)

worker_logger = logging.getLogger("bblab_hla_worker")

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
    hla_allele_list_key: Optional[int] = None
    locus: Optional[HLA_LOCUS] = None
    mismatch_tolerance: Optional[int] = None
    input_fasta: Optional[str] = None

    @model_validator(mode="after")
    def check_instructions_complete(self) -> Self:
        if self.instruction in ("batch", "single_sequence") and (
            self.hla_allele_list_key is None
            or self.locus is None
            or self.mismatch_tolerance is None
            or self.input_fasta is None
        ):
            raise ValueError(
                "HLA allele list, locus, mismatch tolerance, and sequences "
                "must all be specified"
            )
        return self


class HLAToolConsumer(JsonWebsocketConsumer):
    def connect(self):
        self.accept()

        self.session: Session = Session.objects.get(
            pk=self.scope["session"].session_key
        )
        self.run: Optional[Run] = None
        async_to_sync(self.channel_layer.group_add)(
            self.channel_group_name(self.session),
            self.channel_name,
        )

        # Check for an existing run attached to this session, e.g. if this
        # is a second tab/window opened, or if the user has navigated away
        # and then back:
        self.get_run_and_report_status()

    def disconnect(self, close_code):
        async_to_sync(self.channel_layer.group_discard)(
            self.channel_group_name(self.session),
            self.channel_name,
        )

    @staticmethod
    def channel_group_name(session: Session) -> str:
        return f"hla_tool_{session.pk}"

    def create_run(
        self,
        job_instruction: HLAJobInstruction,
    ) -> Run:
        """
        Create a Run in the database for a worker to fill in.

        Note that this does not run as a transaction; rather, the calling
        function should wrap it if desired.
        """

        # Load the desired HLA allele list:
        hla_allele_list: HLAAlleleList = HLAAlleleList.objects.get(
            pk=job_instruction.hla_allele_list_key
        )
        with hla_allele_list.standards_yaml:
            ls: LoadedStandards = HLAAlgorithm.read_hla_standards(
                hla_allele_list.standards_yaml
            )
        example_standard_names: dict[HLA_LOCUS, str] = {
            "A": sorted(ls["standards"]["A"].keys())[0],
            "B": sorted(ls["standards"]["B"].keys())[0],
            "C": sorted(ls["standards"]["C"].keys())[0],
        }

        self.run: Run = Run(
            session=self.session,
            mode=job_instruction.instruction,
            hla_allele_list=hla_allele_list,
            locus=job_instruction.locus,
        )
        self.run.save()

        result: PairExonsResult = pair_exons(
            Bio.SeqIO.parse(StringIO(job_instruction.input_fasta), "fasta"),
            job_instruction.locus,
            ls["standards"][job_instruction.locus][
                example_standard_names[job_instruction.locus]
            ],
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
            self.run.samples_with_invalid_bases.create(name=sample_with_invalid_bases)

        for idx, input_seq in enumerate(result.matched_sequences):
            if job_instruction.instruction == "batch" or (
                job_instruction.instruction == "single_sequence" and idx == 0
            ):
                self.run.interpretations.create(
                    index=idx,
                    name=input_seq.name,
                    status=Interpretation.PENDING,
                    exon2=input_seq.exon2_str,
                    intron=input_seq.intron_str,
                    exon3=input_seq.exon3_str,
                    mismatch_tolerance=job_instruction.mismatch_tolerance,
                )
            else:  # this is a single-sequence run and this is an extra sample
                self.run.extra_samples.create(name=input_seq.name)

        return self.run

    def _create_and_start_run(self, job_instruction: HLAJobInstruction):
        assert job_instruction.instruction in ("batch", "single_sequence")
        with transaction.atomic():
            if self.run is not None:
                try:
                    self.run.refresh_from_db()
                    if not self.run.cancelled and not self.run.is_complete():
                        self.send_json({"status": "run still in progress"})
                        return
                    # Having reached here, we know that the run is complete.
                    self.run.delete()
                except Run.DoesNotExist:
                    pass

            # This populates self.run.
            self.create_run(job_instruction)

        # If the run has any interpretations in it (i.e. it doesn't only
        # contain errors), then kick off the job:
        if self.run.interpretations.count() > 0:
            self.send_json({"status": "starting job"})
            async_to_sync(self.channel_layer.send)(
                "hla_worker",
                {
                    "type": "worker_process_run",
                    "run_id": self.run.id,
                },
            )
        # Either way, report that progress occurred to all websockets:
        async_to_sync(self.channel_layer.group_send)(
            self.channel_group_name(self.session),
            {"type": "websocket_controller_progress_reported"},
        )

    def receive(self, text_data):
        """
        Handle instructions received from the websocket.

        These instructions must be as laid out by HLAJobInstruction.
        """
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
                        self.run.refresh_from_db(
                            from_queryset=Run.objects.prefetch_related(
                                "interpretations"
                            )
                        )
                    except Run.DoesNotExist:
                        pass
                    if not self.run.is_complete() and not self.run.cancelled:
                        run_cancelled = True
                        self.run.cancelled = True
                        self.run.save()

                if run_cancelled:
                    async_to_sync(self.channel_layer.group_send)(
                        self.channel_group_name(self.session),
                        {"type": "websocket_controller_run_cancelled"},
                    )

        elif received.instruction in ("batch", "single_sequence"):
            self._create_and_start_run(received)

    def websocket_controller_run_cancelled(self, event) -> None:
        self.run.refresh_from_db()
        self.send_json({"status": "run cancelled"})

    def websocket_controller_worker_started_run(self, event) -> None:
        # Information we expect back from the worker:
        # - the worker's channel name
        self.worker_channel_name = event["worker_channel_name"]

        # Note: if this message is dropped, we can just confirm it by checking
        # that the interpretation is now running.
        self.send_json({"status": "job started"})

    def websocket_controller_progress_reported(self, event):
        """
        The worker or another HLAToolConsumer reports that something has happened.

        This may be:
        - a run has started;
        - a matching allele pair was found;
        - the interpretation has completed; or
        - a failure.
        Details will be fetched from the database.
        """
        self.get_run_and_report_status()

    def get_run_and_report_status(self):
        """
        Attach to the existing run if applicable and report its status.
        """
        if self.run is None:
            try:
                self.run = Run.objects.prefetch_related("interpretations").get(
                    session=self.session
                )
            except Run.DoesNotExist:
                self.send_json({"status": "no run found"})
                return
        else:
            try:
                self.run.refresh_from_db(
                    from_queryset=Run.objects.prefetch_related("interpretations")
                )
            except Run.DoesNotExist:
                self.run = None
                self.send_json({"status": "run deleted"})
                return

        if self.run.cancelled:
            self.send_json({"status": "run cancelled"})
            return

        if self.run.mode == self.run.SINGLE_SEQUENCE:
            current_interp: Interpretation = self.run.interpretations.first()

            if current_interp is not None:
                human_readable_status: str = Interpretation.STATUSES[
                    current_interp.status
                ]
                self.send_json(
                    {
                        "status": f"single sequence interpretation {human_readable_status}"
                    }
                )
            else:
                # We are trivially done.
                self.send_json({"status": "single sequence interpretation complete"})

        else:  # this is a batch job
            complete_or_running: str = "running"
            if self.run.is_complete():
                complete_or_running = "complete"
            status: str = f"batch interpretation {complete_or_running}"
            self.send_json({"status": status})


# Types of messages the worker might get:
# - worker_process_run
class StartRunEvent(BaseModel):
    run_id: int


class HLAToolWorkerConsumer(SyncConsumer):
    def worker_process_run(self, event) -> None:
        params: StartRunEvent = StartRunEvent.model_validate(event)

        worker_logger.info(f"Worker {self.channel_name} taking on run {params.run_id}")
        try:
            self.run: Run = Run.objects.get(pk=params.run_id)
            self.run.worker_channel_name = self.channel_name
            self.run.save()

            self.controllers_group_name: str = HLAToolConsumer.channel_group_name(
                self.run.session
            )

            with self.run.hla_allele_list.standards_yaml:
                self.hla_alg: HLAAlgorithm = HLAAlgorithm(
                    HLAAlgorithm.read_hla_standards(
                        self.run.hla_allele_list.standards_yaml
                    )
                )

            # Signal back to the caller that we're starting:
            async_to_sync(self.channel_layer.group_send)(
                self.controllers_group_name,
                {
                    "type": "websocket_controller_worker_started_run",
                    "worker_channel_name": self.channel_name,
                },
            )

            keep_processing: bool = True
            for interp in self.run.interpretations.order_by("index"):
                if not keep_processing:
                    worker_logger.info(
                        f"Run {params.run_id} cancelled; marking interpretation {interp.pk} as stopped."
                    )
                    interp.status = Interpretation.STOPPED
                    interp.save()
                    continue

                worker_logger.debug(
                    f"Run {params.run_id}: starting interpretation {interp.pk}."
                )
                interp = self.perform_interpretation(interp)
                # This object will have been updated by perform_interpretation,
                # so no need to refresh it from DB before this:
                if interp.status == Interpretation.NO_MATCHING_STANDARDS:
                    async_to_sync(self.channel_layer.group_send)(
                        self.controllers_group_name,
                        {
                            "type": "websocket_controller_progress_reported",
                            "description": "no matching standards found",
                            "name": interp.name,
                            "index": interp.index,
                        },
                    )
                elif interp.status == Interpretation.COMPLETE:
                    async_to_sync(self.channel_layer.group_send)(
                        self.controllers_group_name,
                        {
                            "type": "websocket_controller_progress_reported",
                            "description": "interpretation finished",
                            "name": interp.name,
                            "index": interp.index,
                        },
                    )

                worker_logger.info(
                    f"Run {params.run_id}: interpretation {interp.pk} complete with status {interp.status}."
                )
                # Note that there is a third possible result, which is that
                # the interpretation was stopped; this will be dealt with by
                # the next lines.
                self.run.refresh_from_db()
                keep_processing = not self.run.cancelled

        except (
            Run.DoesNotExist,
            Interpretation.DoesNotExist,
            DbMatchingAllelePair.DoesNotExist,
        ):
            # The run and/or session is gone, so we just reset and go back to
            # waiting for instructions.
            worker_logger.info(
                f"Run {params.run_id} has disappeared; processing stopped and returning to ready state."
            )
            self.run = None
            async_to_sync(self.channel_layer.group_send)(
                self.controllers_group_name,
                {"type": "run_disappeared"},
            )

    def perform_interpretation(self, interpretation: Interpretation) -> Interpretation:
        """
        Perform the specified HLA interpretation.

        Returns the input, freshly updated and saved with the result.
        Alternately, it could raise Interpretation.DoesNotExist or
        Run.DoesNotExist, which must be handled by the caller.
        """
        interpretation.status = Interpretation.RUNNING
        interpretation.start_time = datetime.now(tz=UTC)
        interpretation.save()

        locus: HLA_LOCUS = cast(HLA_LOCUS, interpretation.run.locus)
        sequence: HLASequence = HLASequence(
            two=nuc2bin(interpretation.exon2),
            intron=nuc2bin(interpretation.intron),
            three=nuc2bin(interpretation.exon3),
            name=interpretation.name,
            locus=locus,
        )

        matching_standards: list[HLAStandardMatch] = (
            self.hla_alg.get_matching_standards(
                sequence.sequence_for_interpretation,
                self.hla_alg.hla_standards[locus].values(),
                mismatch_threshold=5,  # FIXME do we want this to be configurable?
            )
        )
        # If there are no matching standards, finish the interpretation.
        if len(matching_standards) == 0:
            interpretation.status = Interpretation.NO_MATCHING_STANDARDS
            interpretation.end_time = datetime.now(tz=UTC)
            interpretation.save()
            return interpretation

        alg_stepper: Generator[MatchingAllelePair, None, None] = (
            self.hla_alg.combine_standards_stepper(
                matching_standards,
                sequence.sequence_for_interpretation,
                interpretation.mismatch_tolerance,
            )
        )

        for match_details in alg_stepper:
            worker_logger.debug(f"Interpretation {interpretation.pk}: match found.")
            with transaction.atomic():
                try:
                    interpretation.refresh_from_db()
                except Interpretation.DoesNotExist:
                    raise

                interpretation.matching_allele_pairs.create(
                    allele_1=match_details.allele_1,
                    allele_2=match_details.allele_2,
                    sequence=bin2nuc(match_details.standard_bin),
                )

            self.run.refresh_from_db()
            if self.run.cancelled:
                interpretation.status = Interpretation.STOPPED
                interpretation.end_time = datetime.now(tz=UTC)
                interpretation.save()
                return interpretation

            # Signal back to the controllers that we've got a result:
            async_to_sync(self.channel_layer.group_send)(
                self.controllers_group_name,
                {
                    "type": "websocket_controller_progress_reported",
                    "description": "matching allele pair found",
                },
            )

        # Job is actually finished; do the bookkeeping.
        interpretation.status = Interpretation.COMPLETE
        interpretation.end_time = datetime.now(tz=UTC)
        interpretation.save()
        return interpretation
