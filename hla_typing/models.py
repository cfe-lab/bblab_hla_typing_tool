from django.contrib.sessions.models import Session
from django.core.validators import MinValueValidator
from django.db import models

from easyhla.easyhla import HLAAlgorithm, HLAInterpretation
from easyhla.utils import nuc2bin


class Run(models.Model):
    """
    A discrete HLA interpretation run created by a user of the tool.

    This can represent a single HLA interpretation on a single sequence,
    or a batch job.
    """

    session = models.ForeignKey(Session, on_delete=models.CASCADE)


class Interpretation(models.Model):
    # These are job statuses:
    RUNNING: str = "RUNNING"
    CANCELLED: str = "CANCELLED"
    PENDING: str = "PENDING"
    COMPLETE: str = "COMPLETE"
    FAILED: str = "FAILED"
    STATUSES: dict[str, str] = {
        RUNNING: "running",
        CANCELLED: "cancelled",
        PENDING: "pending",
        COMPLETE: "complete",
        FAILED: "failed",
    }

    # Possible values for the locus of the sequence:
    A: str = "A"
    B: str = "B"
    C: str = "C"
    LOCI: dict[str, str] = {
        A: "A",
        B: "B",
        C: "C",
    }

    run = models.ForeignKey(Run, on_delete=models.CASCADE)
    name = models.CharField(max_length=100)
    status = models.CharField(max_length=10, choices=STATUSES, default=PENDING)

    exon2 = models.CharField(max_length=500)
    intron = models.CharField(max_length=1000)
    exon3 = models.CharField(max_length=500)
    locus = models.CharField(max_length=1, choices=LOCI)

    def build_interpretation() -> HLAInterpretation:
        if self.status != self.COMPLETE:
            raise RuntimeError("HLA algorithm run has not completed")

        # Collect all of the MatchingAllelePairs found and collate them.
        allele_pair_infos: list[tuple[tuple[int, ...], int, tuple[str, str]]] = [
            nuc2bin(ap.sequence), ap.mismatch_count(), (ap.allele_1, ap.allele_2)
            for ap in self.matching_allele_pairs.all()
        ]

        # TOMORROW continue from here




class MatchingAllelePair(models.Model):
    """
    Represents an HLA allele pair that matches our sequence.

    This is meant to encapsulate the values produced by
    `HLAAlgorithm.combine_standards_stepper`.
    """
    interpretation = models.ForeignKey(
        Interpretation,
        on_delete=models.CASCADE,
        related_name="matching_allele_pairs",
    )

    allele_1 = models.CharField(max_length=100)
    allele_2 = models.CharField(max_length=100)

    sequence = models.CharField(max_length=600)  # probably only 270 + 276 is needed

    def mismatch_count(self) -> int:
        return self.mismatches.count()


class Mismatch(models.Model):
    matching_allele_pair = models.ForeignKey(
        MatchingAllelePair,
        on_delete=models.CASCADE,
        related_name="mismatches",
    )
    index = models.IntegerField(validators=[MinValueValidator(1)])
    observed_base = models.CharField(max_length=1)
    expected_base = models.CharField(max_length=1)
