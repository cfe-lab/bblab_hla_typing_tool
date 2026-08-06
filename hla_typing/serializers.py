from typing import TypedDict

from django.contrib.sessions.models import Session
from hla_algorithm.models import HLAInterpretation
from rest_framework.serializers import (
    HyperlinkedModelSerializer,
    SerializerMethodField,
)

from .models import DbMatchingAllelePair, Interpretation, Run, UnmatchedSequence


class MismatchDict(TypedDict):
    """
    This represents the format we'll serialize an HLAMismatch into.
    """
    index: int
    sequence_base: str
    standard_base: str


class DbMatchingAllelePairSerializer(HyperlinkedModelSerializer):
    mismatches = SerializerMethodField()

    class Meta:
        model = DbMatchingAllelePair
        fields = [
            "url",
            "found_at",
            "allele_1",
            "allele_2",
            "sequence",
            "mismatches",
        ]

    def get_mismatches(self, obj: DbMatchingAllelePair) -> dict[int, MismatchDict]:
        mismatches: dict[int, MismatchDict] = {}
        for hla_mismatch in obj.mismatches():
            mismatches[hla_mismatch.index] = {
                "index": hla_mismatch.index,
                "sequence_base": hla_mismatch.sequence_base,
                "standard_base": hla_mismatch.standard_base,
            }
        return mismatches


class CombinedMismatch(TypedDict):
    observed_base: str
    expected_bases: set[str]


class InterpretationSerializer(HyperlinkedModelSerializer):
    matching_allele_pairs = DbMatchingAllelePairSerializer(many=True)

    alleles_clean = SerializerMethodField()
    alleles_all = SerializerMethodField()
    ambiguous = SerializerMethodField()
    homozygous = SerializerMethodField()
    mismatch_count = SerializerMethodField()
    mismatches = SerializerMethodField()

    class Meta:
        model = Interpretation
        fields = [
            "url",
            "start_time",
            "end_time",
            "index",
            "name",
            "status",
            "exon2",
            "intron",
            "exon3",
            "locus",
            "matching_allele_pairs",
            "alleles_clean",
            "alleles_all",
            "ambiguous",
            "homozygous",
            "mismatch_count",
            "mismatches",
        ]

    def get_alleles_clean(self, obj: Interpretation) -> str | None:
        try:
            interp: HLAInterpretation = obj.as_hla_interpretation
        except RuntimeError:  # the job isn't complete
            return None
        alleles_clean: str
        _, alleles_clean, __ = interp.best_common_allele_pair()
        return alleles_clean

    def get_alleles_all(self, obj: Interpretation) -> str | None:
        try:
            return obj.best_matching_allele_pairs.stringify(sorted=True)
        except RuntimeError:
            return None

    def get_ambiguous(self, obj: Interpretation) -> bool | None:
        try:
            return obj.best_matching_allele_pairs.is_ambiguous()
        except RuntimeError:
            return None

    def get_homozygous(self, obj: Interpretation) -> bool | None:
        try:
            return obj.best_matching_allele_pairs.is_homozygous()
        except RuntimeError:
            return None

    def get_mismatch_count(self, obj: Interpretation) -> int | None:
        try:
            return obj.as_hla_interpretation.lowest_mismatch_count()
        except RuntimeError:
            return None

    def get_mismatches(self, obj: Interpretation) -> str | None:
        """
        Report all mismatches for this interpretation as a string.

        The bblab tool's reported mismatches are done differently from how the
        CfE clinical report's mismatches are reported.  Here, all of the "best"
        matching allele pairs (judged by number of mismatches) have their
        mismatches reported as opposed to just a single one.  For example, if
        position 15 of the sequence is a C, while one of the best matches has
        an S in that position while another has a Y, the string will include
        "15:C->S/Y".
        """
        try:
            interp: HLAInterpretation = obj.as_hla_interpretation
        except RuntimeError:  # the job isn't complete
            return None

        combined_mismatches: dict[int, CombinedMismatch] = {}
        for best_match in interp.best_matches():
            for mismatch in interp.matches[best_match].mismatches:
                if mismatch.index not in combined_mismatches:
                    combined_mismatches[mismatch.index] = {
                        "observed_base": mismatch.observed_base,
                        "expected_bases": {mismatch.expected_base},
                    }
                else:
                    if (
                        mismatch.observed_base
                        != combined_mismatches[mismatch.index]["observed_base"]
                    ):
                        error_msg: str = (
                            f'In sequence "{interpretation.hla_sequence.name}", '
                            "different bases were reported in mismatches at "
                            f"position {mismatch.index}."
                        )
                        raise ValueError(error_msg)
                    combined_mismatches[mismatch.index]["expected_bases"].add(
                        mismatch.expected_base
                    )

        best_match_mismatches: list[str] = []
        for mismatch_idx in sorted(combined_mismatches.keys()):
            cm: CombinedMismatch = combined_mismatches[mismatch_idx]
            expected_bases_str: str = "/".join(sorted(cm["expected_bases"]))
            best_match_mismatches.append(
                f"{mismatch_idx}:{cm['observed_base']}->{expected_bases_str}"
            )

        return ";".join(best_match_mismatches)


class UnmatchedSequenceSerializer(HyperlinkedModelSerializer):
    class Meta:
        model = UnmatchedSequence
        fields = [
            "url",
            "run",
            "name",
        ]


class RunSerializer(HyperlinkedModelSerializer):
    unmatched_sequences = UnmatchedSequenceSerializer(many=True)
    interpretations = InterpretationSerializer(many=True)

    currently_running = SerializerMethodField()
    is_complete = SerializerMethodField()

    class Meta:
        model = Run
        fields = [
            "url",
            "session",
            "creation_time",
            "worker_channel_name",
            "mode",
            "cancelled",
            "unmatched_sequences",
            "interpretations",
            "currently_running",
            "is_complete",
        ]

    def get_currently_running(self, obj: Run) -> int | None:
        curr_interp = obj.currently_running():
        if curr_interp is not None:
            return curr_interp.index
        return None

    def get_is_complete(self, obj: Run) -> bool:
        return obj.is_complete()
