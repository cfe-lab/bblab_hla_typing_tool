from datetime import datetime
from operator import itemgetter
from typing import TypedDict

from hla_algorithm.hla_algorithm import HLAAlgorithm
from hla_algorithm.models import HLACombinedStandard, HLAInterpretation
from hla_algorithm.utils import allele_pair_sort_key, sort_allele_pairs
from rest_framework.serializers import (
    ModelSerializer,
    SerializerMethodField,
)

from .models import (
    BadLengthSample,
    DbMatchingAllelePair,
    ExtraSample,
    Interpretation,
    Run,
    SampleWithInvalidBases,
    UnmatchedExon2,
    UnmatchedExon3,
)


class MismatchDict(TypedDict):
    """
    This represents the format we'll serialize an HLAMismatch into.
    """

    index: int
    sequence_base: str
    standard_base: str


class MatchingAllelePairDict(TypedDict):
    """
    This represents the format produced by DbMatchingAllelePairSerializer.
    """

    id: int
    found_at: datetime
    allele_1: str
    allele_2: str
    sequence: str
    mismatches: dict[int, MismatchDict]


class CombinedMatchDict(TypedDict):
    sequence: str
    mismatches: dict[int, MismatchDict]
    mismatch_count: int
    matches: list[MatchingAllelePairDict]


class DbMatchingAllelePairSerializer(ModelSerializer):
    mismatches = SerializerMethodField()

    class Meta:
        model = DbMatchingAllelePair
        fields = [
            "id",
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


class SerializedCombinedMismatch(TypedDict):
    index: int
    observed_base: str
    expected_bases: list[str]


class SerializedAllelePair(TypedDict):
    allele_1: str
    allele_2: str


class InterpretationSerializer(ModelSerializer):
    matching_allele_pairs = DbMatchingAllelePairSerializer(many=True)

    alleles_clean = SerializerMethodField()
    alleles_all = SerializerMethodField()
    ambiguous = SerializerMethodField()
    homozygous = SerializerMethodField()
    mismatch_count = SerializerMethodField()
    mismatches = SerializerMethodField()

    combined_matches = SerializerMethodField()

    class Meta:
        model = Interpretation
        fields = [
            "id",
            "start_time",
            "end_time",
            "index",
            "name",
            "status",
            "exon2",
            "intron",
            "exon3",
            "mismatch_tolerance",
            "matching_allele_pairs",
            "alleles_clean",
            "alleles_all",
            "ambiguous",
            "homozygous",
            "mismatch_count",
            "mismatches",
            "combined_matches",
        ]

    def get_alleles_clean(self, obj: Interpretation) -> str | None:
        try:
            interp: HLAInterpretation = obj.as_hla_interpretation
        except RuntimeError:  # the job isn't complete
            return None
        alleles_clean: str
        _, alleles_clean, __ = interp.best_common_allele_pair()
        return alleles_clean

    def get_alleles_all(
        self,
        obj: Interpretation,
    ) -> list[SerializedAllelePair] | None:
        try:
            best_matches: list[tuple[str, str]] = sort_allele_pairs(
                obj.best_matching_allele_pairs.allele_pairs
            )
            return [{"allele_1": ap[0], "allele_2": ap[1]} for ap in best_matches]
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

    def get_mismatches(
        self,
        obj: Interpretation,
    ) -> list[SerializedCombinedMismatch] | None:
        """
        Report all mismatches for this interpretation.

        The bblab tool's reported mismatches are done differently from how the
        CfE clinical report's mismatches are reported.  Here, all of the "best"
        matching allele pairs (judged by number of mismatches) have their
        mismatches reported as opposed to just a single one.  The serialization
        we provide thus includes all of the "expected" bases for the best
        matches.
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
                        "observed_base": mismatch.sequence_base,
                        "expected_bases": {mismatch.standard_base},
                    }
                else:
                    # Note: we can't actually reach this case without
                    # something going wrong upstream.
                    # if (
                    #     mismatch.sequence_base
                    #     != combined_mismatches[mismatch.index]["observed_base"]
                    # ):
                    #     error_msg: str = (
                    #         f'In sequence "{interp.hla_sequence.name}", '
                    #         "different bases were reported in mismatches at "
                    #         f"position {mismatch.index}."
                    #     )
                    #     raise ValueError(error_msg)
                    combined_mismatches[mismatch.index]["expected_bases"].add(
                        mismatch.standard_base
                    )

        serialized_mismatches: list[SerializedCombinedMismatch] = []
        for mismatch_idx, cm in sorted(combined_mismatches.items()):
            serialized_mismatches.append(
                {
                    "index": mismatch_idx,
                    "observed_base": cm["observed_base"],
                    "expected_bases": sorted(cm["expected_bases"]),
                }
            )

        return serialized_mismatches

    def get_combined_matches(self, obj: Interpretation) -> list[CombinedMatchDict]:
        # First, make a lookup table of matching allele pairs.
        maps: dict[tuple[str, str], DbMatchingAllelePair] = {
            (x.allele_1, x.allele_2): x for x in obj.matching_allele_pairs.all()
        }

        # Now, collate the matches by their sequence (since different pairs may
        # produce the same sequence).
        combined_standards: dict[HLACombinedStandard, int] = (
            HLAAlgorithm.collate_matching_allele_pairs(
                [x.as_matching_allele_pair for x in maps.values()],
                mismatch_threshold=obj.mismatch_tolerance,
            )
        )

        # Convert these into serialized output.
        cms: list[CombinedMatchDict] = []
        for cs, mismatch_count in combined_standards.items():
            # Sort the matches using the allele pair sort key provided by the
            # HLA algorithm package:
            curr_matches: list[MatchingAllelePairDict] = [
                DbMatchingAllelePairSerializer(maps[x]).data
                for x in cs.possible_allele_pairs
            ]
            curr_matches.sort(
                key=lambda match: allele_pair_sort_key(
                    (match["allele_1"], match["allele_2"])
                )
            )
            # There's at least one allele pair in this combined standard:
            cms.append(
                {
                    "sequence": curr_matches[0]["sequence"],
                    "mismatches": curr_matches[0]["mismatches"],
                    "mismatch_count": mismatch_count,
                    "matches": curr_matches,
                }
            )

        # First sort by the name using the allele pair sort key provided by the
        # HLA algorithm package:
        cms.sort(
            key=lambda cmd: allele_pair_sort_key(
                (cmd["matches"][0]["allele_1"], cmd["matches"][0]["allele_2"])
            )
        )
        # Then sort by the number of mismatches (ascending).
        cms.sort(key=itemgetter("mismatch_count"))

        return cms


class UnmatchedExon2Serializer(ModelSerializer):
    class Meta:
        model = UnmatchedExon2
        fields = [
            "id",
            "run",
            "name",
        ]


class UnmatchedExon3Serializer(ModelSerializer):
    class Meta:
        model = UnmatchedExon3
        fields = [
            "id",
            "run",
            "name",
        ]


class BadLengthSampleSerializer(ModelSerializer):
    class Meta:
        model = BadLengthSample
        fields = [
            "id",
            "run",
            "name",
            "sequence_length",
        ]


class SampleWithInvalidBasesSerializer(ModelSerializer):
    class Meta:
        model = SampleWithInvalidBases
        fields = [
            "id",
            "run",
            "name",
        ]


class ExtraSampleSerializer(ModelSerializer):
    class Meta:
        model = ExtraSample
        fields = [
            "id",
            "run",
            "name",
        ]


class RunSerializer(ModelSerializer):
    unmatched_exon2s = UnmatchedExon2Serializer(many=True)
    unmatched_exon3s = UnmatchedExon3Serializer(many=True)
    bad_length_samples = BadLengthSampleSerializer(many=True)
    samples_with_invalid_bases = SampleWithInvalidBasesSerializer(many=True)
    extra_samples = ExtraSampleSerializer(many=True)
    interpretations = InterpretationSerializer(many=True)

    class Meta:
        model = Run
        fields = [
            "id",
            "creation_time",
            "worker_channel_name",
            "mode",
            "cancelled",
            "unmatched_exon2s",
            "unmatched_exon3s",
            "bad_length_samples",
            "samples_with_invalid_bases",
            "extra_samples",
            "interpretations",
        ]
