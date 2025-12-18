import json
from enum import Enum
from io import StringIO
from typing import Literal, Optional, Self, TypedDict, cast

import Bio
from asgiref.sync import async_to_sync
from Bio.Seq import MutableSeq, Seq
from channels.generic.websocket import WebsocketConsumer
from hla_algorithm.hla_algorithm import HLAAlgorithm, LoadedStandards
from hla_algorithm.models import HLASequence, HLAStandard
from hla_algorithm.utils import HLA_LOCUS, EXON_NAME
from pydantic import BaseModel, model_validator

from .bblab_lib import pair_exons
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
    def connect(self):
        self.accept()

    def disconnect(self, close_code):
        pass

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

            self.completed_interpretations

            # Kick off the job:
            async_to_sync(self.channel_layer.send)(
                "hla-worker",
                {
                    "type": "batch",
                    "id": self.scope["session"].id,
                    "interpretation": self.interpretations[0].id,
                },
            )

            # Report back the unmatched sequences:
            self.send_json(
                {
                    "status": "job started",
                    "unmatched": list(unmatched[received.locus].keys())
                },
            )

    def step_completed(self, event):
        # This is received from the worker and signifies that a matching
        # allele pair was found.
        # event should contain the database ID of the matching allele pair
        # that was just found:
        matching_allele_pair: MatchingAllelePair = MatchingAllelePair.get(event["pair_id"])
        # Actually at this point we should really get *all* the pairs, in case
        # a message was dropped.
