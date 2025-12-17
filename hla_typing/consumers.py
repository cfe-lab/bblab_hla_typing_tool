import json
from enum import Enum
from io import StringIO
from typing import Literal, TypedDict, cast

import Bio
from asgiref.sync import async_to_sync
from channels.generic.websocket import WebsocketConsumer
from hla_algorithm.utils import HLA_LOCUS

from .models import Interpretation, Run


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


class HLAJobInstruction(TypedDict):
    instruction: JOB_INSTRUCTION_TYPE
    locus: Optional[HLA_LOCUS]
    mismatches: Optional[int]
    input_fasta: Optional[str]


class HLAToolConsumer(WebsocketConsumer):
    def connect(self):
        self.accept()

    def disconnect(self, close_code):
        pass

    def receive(self, text_data):
        received: HLAJobInput = cast(HLAJobInput, json.loads(text_data))

        if received["instruction"] == "cancel":
            async_to_sync(self.channel_layer.send)(
                "hla-worker",
                {
                    "type": "cancel",
                    "id": self.scope["session"].id,
                }
            )

        elif received["instruction"] == "batch":
            # Load up the database, then:
            self.run: Run = Run(session=self.scope["session"])
            self.run.save()

            for input_seq in Bio.SeqIO.parse(StringIO(received["input_fasta"]), "fasta"):
                # input_seq is of type SeqRecord; unpack this into exon2, intron, exon3
                # and load up an interpretation:
                self.run.interpretations.create(
                    name=FIXME,  # get this from input_seq
                    status="pending",
                    exon2=FIXME,
                    intron=FIXME,
                    exon3=FIXME,
                    locus=received["locus"],
                )

            async_to_sync(self.channel_layer.send)(
                "hla-worker",
                {
                    "type": "batch",
                    "id": self.scope["session"].id,
                }
            )
