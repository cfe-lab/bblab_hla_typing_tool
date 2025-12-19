import json
from enum import Enum
from io import StringIO
from typing import Literal, Optional, Self, TypedDict, cast

import Bio
from asgiref.sync import async_to_sync
from Bio.Seq import MutableSeq, Seq
from channels.generic.websocket import WebsocketConsumer
from hla_algorithm.hla_algorithm import HLAAlgorithm, LoadedStandards
from hla_algorithm.models import HLAInterpretation, HLASequence, HLAStandard
from hla_algorithm.utils import HLA_LOCUS, EXON_NAME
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
    def connect(self):
        self.accept()

    def disconnect(self, close_code):
        pass

    def assign_interpretation_to_worker(self, interp: Interpretation):
        async_to_sync(self.channel_layer.send)(
            "hla-worker",
            {
                "type": "start_interpretation",
                "id": self.scope["session"].id,
                "interpretation": interp.id,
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
            self.unmatched: dict[EXON_NAME, dict[str, Seq | MutableSeq | None]]]
            sequences, self.unmatched = pair_exons(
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

            self.current_interp_idx: int = 0

            # Kick off the job:
            self.assign_interpretation_to_worker(self.interpretations[0])

    def worker_started_run(self, event) -> None:
        # Information we expect back from the worker:
        # - the worker's channel name
        self.worker_channel_name = event["worker_channel_name"]

        # Note: if this message is dropped, we can just confirm it by checking that the interp is now running

        # Report back the unmatched sequences:
        self.send_json(
            {
                "status": "job started",
                "unmatched": list(unmatched[received.locus].keys())
            },
        )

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

        current_interp = self.interpretations[self.current_interp_idx].refresh()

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
                    "type": "continue",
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
