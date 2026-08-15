from operator import itemgetter
from typing import TypedDict

from django.contrib.sessions.models import Session
from hla_algorithm.models import AllelePairs, HLAInterpretation
from hla_algorithm.utils import allele_pair_sort_key, sort_allele_pairs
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


class MatchingAllelePairDict(TypedDict):
    """
    This represents the format produced by DbMatchingAllelePairSerializer.
    """

    url: str
    found_at: datetime
    allele_1: str
    allele_2: str
    sequence: str
    mismatches: dict[int, MismatchDict]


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


class SerializedCombinedMismatch(TypedDict):
    index: int
    observed_base: str
    expected_bases: list[str]


class SerializedAllelePair(TypedDict):
    allele_1: str
    allele_2: str


class InterpretationSerializer(HyperlinkedModelSerializer):
    matching_allele_pairs = DbMatchingAllelePairSerializer(many=True)

    alleles_clean = SerializerMethodField()
    alleles_all = SerializerMethodField()
    ambiguous = SerializerMethodField()
    homozygous = SerializerMethodField()
    mismatch_count = SerializerMethodField()
    mismatches = SerializerMethodField()

    matching_allele_pairs_presentable = SerializerMethodField()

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
            "matching_allele_pairs_presentable",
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
            best_matches: AllelePairs = sort_allele_pairs(
                obj.best_matching_allele_pairs.allele_pairs
            )
            return [
                {"allele_1": ap[0], "allele_2": ap[1]}
                for ap in best_matches.allele_pairs
            ]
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
                        "observed_base": mismatch.observed_base,
                        "expected_bases": {mismatch.expected_base},
                    }
                else:
                    if (
                        mismatch.observed_base
                        != combined_mismatches[mismatch.index]["observed_base"]
                    ):
                        error_msg: str = (
                            f'In sequence "{interp.hla_sequence.name}", '
                            "different bases were reported in mismatches at "
                            f"position {mismatch.index}."
                        )
                        raise ValueError(error_msg)
                    combined_mismatches[mismatch.index]["expected_bases"].add(
                        mismatch.expected_base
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

    def get_matching_allele_pairs_presentable(
        self, obj: Interpretation
    ) -> list[MatchingAllelePairDict] | None:  # figure out the return type later
        try:
            interp: HLAInterpretation = obj.as_hla_interpretation
        except RuntimeError:  # the job isn't complete
            return None

        # Decorate the matching allele pairs with the number of mismatches
        # and the "name" (the actual allele pair, i.e. "B*57:01:03 - B*59:01:22").
        maps_for_sorting: list[tuple[int, tuple[str, str], DbMatchingAllelePair]] = [
            (len(map.mismatches()), (map.allele_1, map.allele_2), map)
            for map in interp.matching_allele_pairs.all()
        ]

        # First sort by the name using the allele pair sort key provided by the
        # HLA algorithm package:
        maps_for_sorting.sort(
            key=lambda decorated_ap: allele_pair_sort_key(decorated_ap[1])
        )
        # Then sort by the number of mismatches (ascending).
        maps_for_sorting.sort(key=itemgetter(0))

        return [
            DbMatchingAllelePairSerializer(map).data for _, __, map in maps_for_sorting
        ]


class UnmatchedExon2Serializer(HyperlinkedModelSerializer):
    class Meta:
        model = UnmatchedExon2
        fields = [
            "url",
            "run",
            "name",
        ]


class UnmatchedExon3Serializer(HyperlinkedModelSerializer):
    class Meta:
        model = UnmatchedExon3
        fields = [
            "url",
            "run",
            "name",
        ]


class BadLengthSampleSerializer(HyperlinkedModelSerializer):
    class Meta:
        model = BadLengthSample
        fields = [
            "url",
            "run",
            "name",
            "sequence_length",
        ]


class SampleWithInvalidBasesSerializer(HyperlinkedModelSerializer):
    class Meta:
        model = SampleWithInvalidBases
        fields = [
            "url",
            "run",
            "name",
        ]


class RunSerializer(HyperlinkedModelSerializer):
    unmatched_exon2s = UnmatchedExon2Serializer(many=True)
    unmatched_exon3s = UnmatchedExon3Serializer(many=True)
    bad_length_samples = BadLengthSampleSerializer(many=True)
    samples_with_invalid_bases = SampleWithInvalidBasesSerializer(many=True)
    interpretations = InterpretationSerializer(many=True)

    # currently_running = SerializerMethodField()
    # is_complete = SerializerMethodField()

    class Meta:
        model = Run
        fields = [
            "url",
            "session",
            "creation_time",
            "worker_channel_name",
            "mode",
            "cancelled",
            "unmatched_exon2s",
            "unmatched_exon3s",
            "bad_length_samples",
            "samples_with_invalid_bases",
            "interpretations",
            # "currently_running",
            # "is_complete",
        ]

    # def get_currently_running(self, obj: Run) -> int | None:
    #     curr_interp = obj.currently_running():
    #     if curr_interp is not None:
    #         return curr_interp.index
    #     return None

    # def get_is_complete(self, obj: Run) -> bool:
    #     return obj.is_complete()
