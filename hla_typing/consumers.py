import json
from io import StringIO
from typing import Generator, Literal, Optional, Self, cast

import Bio
from asgiref.sync import async_to_sync
from Bio.Seq import MutableSeq, Seq
from channels.consumer import SyncConsumer
from channels.exceptions import StopConsumer
from channels.generic.websocket import WebsocketConsumer

from django.contrib.sessions.models import Session
from django.db import transaction

from hla_algorithm.hla_algorithm import HLAAlgorithm, LoadedStandards
from hla_algorithm.models import HLAInterpretation, HLASequence, HLAStandard, HLAStandardMatch
from hla_algorithm.utils import HLA_LOCUS, EXON_NAME, bin2nuc, nuc2bin
from pydantic import BaseModel, model_validator

from .bblab_lib import HLAInterpretationRow, pair_exons
from .models import Interpretation, MatchingAllelePair, Run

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
        try:
            self.run = Run.objects.get(session=self.session)
        except Run.DoesNotExist:
            pass

    def disconnect(self, close_code):
        async_to_sync(self.channel_layer.group_discard)(
            self.channel_group_name(self.session),
            self.channel_name,
        )

    def assign_interpretation_to_worker(self, interp: Interpretation):
        async_to_sync(self.channel_layer.send)(
            "hla-worker",
            {
                "type": "start_interpretation",
                "session_id": self.session.id,
                "interpretation_id": interp.id,
            },
        )

    def receive(self, text_data):
        received: HLAJobInstruction = HLAJobInstruction.model_validate(
            json.loads(text_data)
        )

        if received.instruction == "cancel":
            async_to_sync(self.channel_layer.send)(
                "hla-worker",
                {
                    "type": "cancel",
                    "id": self.scope["session"].id,
                },
            )

        elif received.instruction in ("batch", "single_sequence"):
            self.mode: Literal["batch", "single_sequence"] = received.instruction

            # Load up the database, then send a message to the worker to get
            # started.
            self.run: Run = Run(session=self.scope["session"])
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

            self.unmatched_sequences: list[str] = list(
                unmatched[received.locus].keys()
            )

            self.interpretations: list[Interpretation] = []
            for input_seq in sequences:
                self.interpretations.append(
                    self.run.interpretations.create(
                    name=input_seq.name,
                    status="pending",
                    exon2=input_seq.two,
                    intron=input_seq.intron,
                    exon3=input_seq.three,
                    locus=received.locus,
                )
            )

            self.current_interp_idx: int = 0

            # Report back the unmatched sequences:
            self.send_json(
                {
                    "status": "starting job",
                    "unmatched": list(unmatched[received.locus].keys()),
                },
            )

            # Kick off the job:
            self.assign_interpretation_to_worker(self.interpretations[0])

    def worker_started_run(self, event) -> None:
        # Information we expect back from the worker:
        # - the worker's channel name
        self.worker_channel_name = event["worker_channel_name"]

        # Note: if this message is dropped, we can just confirm it by checking that the interp is now running

        # Report back the unmatched sequences:
        self.send_json({"status": "job started"})

    def continue_run(self) -> None:
        self.current_interp_idx += 1
        if self.current_interp_idx > len(self.interpretations):
            # We've finished all of the interpretations; notify the frontend.
            self.send_json({"status": "run_completed"})
            return

        self.assign_interpretation_to_worker(self.interpretations[self.current_interp_idx])

    def progress_reported(self, event):
        # The worker reports that something has happened: a matching allele pair
        # was found, or the interpretation has completed, or maybe a failure.
        # We go to the DB to find out the details.

        current_interp: Interpretation = (
            self.interpretations[self.current_interp_idx].refresh()
        )

        if current_interp.status == Interpretation.RUNNING and self.mode == "single_sequence":
            matching_allele_pairs: list[MatchingAllelePair] = current_interp.matching_allele_pairs.all()

            self.send_json(
                {
                    "status": "running",
                    "matches": [
                        {
                            "allele_1": map.allele_1,
                            "allele_2": map.allele_2,
                            "sequence": map.sequence,
                            "mismatches": [
                                mm.model_dump() for mm in map.mismatches.all()
                            ],
                        }
                        for map in current_interp.matching_allele_pairs.all()
                    ]
                }
            )

            # Tell the worker to continue.
            async_to_sync(self.channel_layer.send)(
                "hla-worker",
                {
                    "type": "continue_interpretation",
                    "id": self.scope["session"].id,
                },
            )

        elif current_interp.status == Interpretation.COMPLETE:
            self.send_json(
                {
                    "status": "interpretation_completed",
                    "result": HLAInterpretationRow.summary_row(
                        current_interp.build_interpretation()
                    ).model_dump()
                }
            )
            self.continue_run()

        elif current_interp.status == Interpretation.FAILED:
            self.send_json(
                {
                    "status": "interpretation_failed",
                }  # do we have any other details that we could send?  maybe pack it into the event
            )

        else:  # cancelled or pending
            pass  # is this a failure?  why did we trigger this on a cancelled/pending job?



# Types of messages the worker might get:
# - cancel
# - start_interpretation
# - continue

class StartInterpretationEvent(BaseModel):
    session_id: int
    interpretation_id: int
    mismatch_tolerance: int = 0


class HLAToolWorkerConsumer(SyncConsumer):

    def cancel(self, event) -> None:
        raise StopConsumer()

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

        self.alg_stepper: Generator[tuple[tuple[int, ...], int, tuple[str, str]], None, None] = (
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

        self.do_a_step()

    def do_a_step(self):
        try:
            match_details = tuple[tuple[int, ...], int, tuple[str, str]] = self.alg_stepper.next()
        except StopIteration:
            # Job is actually finished; do the bookkeeping.
            self.interpretation.status = Interpretation.COMPLETE
            self.interpretation.save()

            # Signal back to the caller that the interpretation is done:
            async_to_sync(self.channel_layer.group_send)(
                self.controllers_group_name,
                {"type": "hla_controllers.progress_reported"}
            )
            return

        seq_bin: tuple[int, ...] = match_details[0]
        allele_pair: tuple[str, str] = match_details[2]
        self.interpretation.matching_allele_pairs.create(
            allele_1=allele_pair[0],
            allele_2=allele_pair[1],
            sequence=bin2nuc(seq_bin),
        )

        # Signal back to the caller that we've got a result:
        async_to_sync(self.channel_layer.group_send)(
            HLAToolConsumer.channel_ "hla_controllers",
            {"type": "hla_controllers.progress_reported"}
        )


    def continue_interpretation(self, event):
        pass
