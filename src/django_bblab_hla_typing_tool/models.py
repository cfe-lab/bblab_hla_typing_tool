from functools import cached_property
from gettext import gettext
from typing import cast

from django.contrib.sessions.models import Session
from django.core.exceptions import ValidationError
from django.db import models
from hla_algorithm.hla_algorithm import HLAAlgorithm, HLAInterpretation
from hla_algorithm.models import (
    AllelePairs,
    HLACombinedStandard,
    HLAMatchDetails,
    HLAMismatch,
    HLASequence,
    MatchingAllelePair,
)
from hla_algorithm.utils import HLA_LOCUS, nuc2bin

_ = gettext


class HLAAlleleList(models.Model):
    name = models.CharField(max_length=500, default="")
    standards_yaml = models.FileField()


class Run(models.Model):
    """
    A discrete HLA interpretation run created by a user of the tool.

    This can represent a single HLA interpretation on a single sequence,
    or a batch job.
    """

    BATCH: str = "batch"
    SINGLE_SEQUENCE: str = "single_sequence"
    JOB_TYPES: dict[str, str] = {
        BATCH: "batch",
        SINGLE_SEQUENCE: "single sequence",
    }

    # Possible values for the locus of the sequences in the run:
    A: str = "A"
    B: str = "B"
    C: str = "C"
    LOCI: dict[str, str] = {
        A: "A",
        B: "B",
        C: "C",
    }

    session = models.OneToOneField(
        Session,
        on_delete=models.CASCADE,
        null=False,
    )
    creation_time = models.DateTimeField(auto_now_add=True)
    worker_channel_name = models.CharField(max_length=500, default="", blank=True)
    mode = models.CharField(max_length=20, choices=JOB_TYPES, default=SINGLE_SEQUENCE)
    locus = models.CharField(max_length=1, choices=LOCI)
    hla_allele_list = models.ForeignKey(HLAAlleleList, on_delete=models.CASCADE)
    cancelled = models.BooleanField(null=False, default=False)

    failed = models.BooleanField(null=False, default=False)
    failure_reason = models.CharField(max_length=2000, default="", blank=True)

    def is_complete(self) -> bool:
        if self.failed:
            return True
        return all(
            interp.status
            in (
                Interpretation.COMPLETE,
                Interpretation.FAILED,
                Interpretation.NO_MATCHING_STANDARDS,
                Interpretation.STOPPED,
            )
            for interp in self.interpretations.all()
        )

    def clean(self):
        errors: list[ValidationError] = []

        if self.failed and self.failure_reason == "":
            errors.append(
                ValidationError(
                    _("Failed run should have a failure reason"),
                    code="failed_without_reason",
                )
            )

        if self.mode == self.SINGLE_SEQUENCE:
            for error_mgr in (
                self.unmatched_exon2s,
                self.unmatched_exon3s,
                self.bad_length_samples,
                self.samples_with_invalid_bases,
            ):
                if error_mgr.count() > 0:
                    errors.append(
                        ValidationError(
                            _(
                                "Single sequence Run should not contain any erroneous samples"
                            ),
                            code="erroneous_samples",
                        )
                    )

            if self.interpretations.count() > 1:
                errors.append(
                    ValidationError(
                        _(
                            "Single sequence Run should not contain multiple Interpretations"
                        ),
                        code="multiple_interpretations",
                    )
                )

        if len(errors) == 1:
            raise errors[0]
        elif len(errors) > 1:
            raise ValidationError(errors)


class UnmatchedExon2(models.Model):
    """
    Represents an unmatched uploaded exon2 sequence.
    """

    run = models.ForeignKey(
        Run,
        on_delete=models.CASCADE,
        related_name="unmatched_exon2s",
    )
    name = models.CharField(max_length=100)


class UnmatchedExon3(models.Model):
    """
    Represents an unmatched uploaded exon3 sequence.
    """

    run = models.ForeignKey(
        Run,
        on_delete=models.CASCADE,
        related_name="unmatched_exon3s",
    )
    name = models.CharField(max_length=100)


class BadLengthSample(models.Model):
    """
    Represents a sample whose sequence is of an incorrect length.
    """

    run = models.ForeignKey(
        Run,
        on_delete=models.CASCADE,
        related_name="bad_length_samples",
    )
    name = models.CharField(max_length=100)
    sequence_length = models.PositiveIntegerField()


class SampleWithInvalidBases(models.Model):
    """
    Represents a sample whose sequence contains invalid bases.
    """

    run = models.ForeignKey(
        Run,
        on_delete=models.CASCADE,
        related_name="samples_with_invalid_bases",
    )
    name = models.CharField(max_length=100)


class Interpretation(models.Model):
    # These are job statuses:
    PENDING: str = "PENDING"
    RUNNING: str = "RUNNING"
    COMPLETE: str = "COMPLETE"
    FAILED: str = "FAILED"
    NO_MATCHING_STANDARDS: str = "NO_MATCHING_STANDARDS"
    STOPPED: str = "STOPPED"

    STATUSES: dict[str, str] = {
        PENDING: "pending",
        RUNNING: "running",
        COMPLETE: "complete",
        FAILED: "failed",
        NO_MATCHING_STANDARDS: "no matching standards",
        STOPPED: "stopped",
    }

    run = models.ForeignKey(
        Run, on_delete=models.CASCADE, related_name="interpretations"
    )

    start_time = models.DateTimeField(null=True)
    end_time = models.DateTimeField(null=True)

    index = models.PositiveIntegerField()
    name = models.CharField(max_length=100)
    status = models.CharField(max_length=50, choices=STATUSES, default=PENDING)

    exon2 = models.CharField(max_length=500)
    intron = models.CharField(max_length=1000)
    exon3 = models.CharField(max_length=500)

    # "Positive" is a misnomer; this allows 0.
    mismatch_tolerance = models.PositiveIntegerField(default=0)

    def get_hla_sequence(self) -> HLASequence:
        return HLASequence(
            two=nuc2bin(self.exon2),
            intron=nuc2bin(self.intron),
            three=nuc2bin(self.exon3),
            name=self.name,
            locus=cast(HLA_LOCUS, self.run.locus),
        )

    @cached_property
    def as_hla_interpretation(self) -> HLAInterpretation:
        if self.status in (self.PENDING, self.RUNNING):
            raise RuntimeError("Analysis has not completed")
        elif self.status in (self.FAILED, self.NO_MATCHING_STANDARDS, self.STOPPED):
            raise RuntimeError("Analysis did not complete successfully")

        # Collect all of the MatchingAllelePairs found and collate them.
        combined_standards_and_counts: dict[HLACombinedStandard, int] = (
            HLAAlgorithm.collate_matching_allele_pairs(
                [ap.as_matching_allele_pair for ap in self.matching_allele_pairs.all()],
                self.mismatch_tolerance,
            )
        )

        locus: HLA_LOCUS = cast(HLA_LOCUS, self.run.locus)
        return HLAInterpretation(
            hla_sequence=self.get_hla_sequence(),
            matches={
                combined_std: HLAMatchDetails(
                    mismatches=HLAAlgorithm.get_mismatches(
                        combined_std.standard_bin,
                        self.get_hla_sequence().sequence_for_interpretation,
                        locus,
                    ),
                )
                for combined_std in combined_standards_and_counts
            },
            allele_frequencies=HLAAlgorithm.load_default_hla_frequencies()[locus],
        )

    @cached_property
    def best_matching_allele_pairs(self) -> AllelePairs:
        return self.as_hla_interpretation.best_matching_allele_pairs()


class DbMatchingAllelePair(models.Model):
    """
    Represents an HLA allele pair that matches our sequence.

    This is meant to encapsulate the values produced by
    `HLAAlgorithm.combine_standards_stepper`, which are `MatchingAllelePair`
    objects.
    """

    interpretation = models.ForeignKey(
        Interpretation,
        on_delete=models.CASCADE,
        related_name="matching_allele_pairs",
    )

    found_at = models.DateTimeField(auto_now_add=True)

    allele_1 = models.CharField(max_length=100)
    allele_2 = models.CharField(max_length=100)

    sequence = models.CharField(max_length=600)  # probably only 270 + 276 is needed

    def mismatches(self) -> list[HLAMismatch]:
        return HLAAlgorithm.get_mismatches(
            nuc2bin(self.sequence),
            self.interpretation.get_hla_sequence().sequence_for_interpretation,
            cast(HLA_LOCUS, self.interpretation.run.locus),
        )

    @cached_property
    def as_matching_allele_pair(self) -> MatchingAllelePair:
        return MatchingAllelePair(
            standard_bin=nuc2bin(self.sequence),
            mismatch_count=len(self.mismatches()),
            allele_1=self.allele_1,
            allele_2=self.allele_2,
        )
