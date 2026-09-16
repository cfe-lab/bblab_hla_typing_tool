from contextlib import nullcontext
from typing import TypedDict

import pytest

from .models import DbMatchingAllelePair, Interpretation
from .serializers import (
    DbMatchingAllelePairSerializer,
    InterpretationSerializer,
    MismatchDict,
    SerializedCombinedMismatch,
)


@pytest.mark.parametrize(
    "sequence, expected_result_context",
    [
        pytest.param(
            "A" * 99 + "C" + "A" * 99 + "R" + "A" * 70 + "G" * 99 + "T" + "G" * 176,
            nullcontext(
                {
                    100: {"index": 100, "sequence_base": "A", "standard_base": "C"},
                    200: {"index": 200, "sequence_base": "A", "standard_base": "R"},
                    370: {"index": 370, "sequence_base": "G", "standard_base": "T"},
                },
            ),
            id="good_case",
        ),
        pytest.param(
            "",
            pytest.raises(ValueError, match="standard must be non-trivial"),
            id="zero_length_sequence",
        ),
        pytest.param(
            "A" * 270 + "T" * 100 + "G" * 276,
            pytest.raises(
                ValueError, match="standard and sequence must be the same length"
            ),
            id="wrong_length_sequence",
        ),
    ],
)
def test_db_matching_allele_pair_mismatches(
    interp: Interpretation,
    sequence: str,
    expected_result_context,
):
    matching_allele_pair: DbMatchingAllelePair = interp.matching_allele_pairs.create(
        allele_1="B*01:01:01",
        allele_2="B*02:02:02",
        sequence=sequence,
    )
    map_serializer = DbMatchingAllelePairSerializer(matching_allele_pair)
    with expected_result_context as e:
        # assert map_serializer.get_mismatches(matching_allele_pair) == e
        assert map_serializer.data["mismatches"] == e


def test_interpretation_serializer_accessors_analysis_not_complete(
    interp: Interpretation,
):
    interp.status = Interpretation.RUNNING
    int_ser = InterpretationSerializer(interp)

    # These fields should all be none:
    fields_that_should_be_none = [
        "alleles_clean",
        "alleles_all",
        "ambiguous",
        "homozygous",
        "mismatch_count",
        "mismatches",
    ]
    for field_name in fields_that_should_be_none:
        assert int_ser.data[field_name] is None


def test_interpretation_serializer_accessors(interp: Interpretation):
    # Create a few matches that all have one mismatch.
    interp.matching_allele_pairs.create(
        allele_1="B*15:01:01",
        allele_2="B*17:02:02",
        sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
    )  # doesn't appear at all in frequencies
    interp.matching_allele_pairs.create(
        allele_1="B*01:01:01",
        allele_2="B*02:02:02",
        sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
    )  # identical to the first one, doesn't appear at all in frequencies
    interp.matching_allele_pairs.create(
        allele_1="B*15:15:15",
        allele_2="B*100:01:01",
        sequence="A" * 199 + "C" + "A" * 70 + "G" * 276,
    )  # doesn't appear at all in frequencies
    interp.matching_allele_pairs.create(
        allele_1="B*50:50:50",
        allele_2="B*51:51:51",
        sequence="A" * 270 + "G" * 99 + "C" + "G" * 176,
    )  # doesn't appear at all in frequencies

    int_ser = InterpretationSerializer(interp)

    # Since none of the allele pairs appear in our frequencies file (as of
    # August 31, 2026), the "best allele pair string" is determined by the
    # coordinates in the allele names.
    assert int_ser.data["alleles_clean"] == "B*01:01:01 - B*02:02:02"

    # Here, the alleles will be listed according to their coordinate order.
    assert int_ser.data["alleles_all"] == [
        {"allele_1": "B*01:01:01", "allele_2": "B*02:02:02"},
        {"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"},
        {"allele_1": "B*15:15:15", "allele_2": "B*100:01:01"},
        {"allele_1": "B*50:50:50", "allele_2": "B*51:51:51"},
    ]

    assert int_ser.data["ambiguous"] == True
    assert int_ser.data["homozygous"] == False
    assert int_ser.data["mismatch_count"] == 1
    assert int_ser.data["mismatches"] == [
        {
            "index": 100,
            "observed_base": "A",
            "expected_bases": ["R"],
        },
        {
            "index": 200,
            "observed_base": "A",
            "expected_bases": ["C"],
        },
        {
            "index": 370,
            "observed_base": "G",
            "expected_bases": ["C"],
        },
    ]


@pytest.mark.parametrize(
    "matching_allele_pairs, expected_result",
    [
        # Note: this isn't handled by the underlying HLA algorithm, but it
        # should also never happen -- this would require no possible candidate
        # allele pairs, in which case the analysis would have bailed with
        # status "no matching standards".
        # pytest.param([], [], id="no_matching_allele_pairs"),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),
            ],
            [],
            id="single_matching_allele_pair_no_mismatches",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
            ],
            [
                {
                    "index": 100,
                    "observed_base": "A",
                    "expected_bases": ["R"],
                }
            ],
            id="single_matching_allele_pair_single_mismatch",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),
            ],
            [],
            id="best_match_has_no_mismatches",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 199 + "T" + "A" * 70 + "G" * 276,
                ),
            ],
            [
                {"index": 100, "observed_base": "A", "expected_bases": ["R"]},
                {"index": 200, "observed_base": "A", "expected_bases": ["T"]},
            ],
            id="two_best_matches_no_conflict",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "G" * 276,
                ),
            ],
            [
                {"index": 100, "observed_base": "A", "expected_bases": ["C", "T"]},
            ],
            id="two_best_matches_merged_mismatch",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 99 + "R" + "A" * 70 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "G" * 99 + "Y" + "G" * 176,
                ),
            ],
            [
                {"index": 100, "observed_base": "A", "expected_bases": ["C", "T"]},
                {"index": 200, "observed_base": "A", "expected_bases": ["R"]},
                {"index": 370, "observed_base": "G", "expected_bases": ["Y"]},
            ],
            id="two_best_matches_one_mismatch_merged_other_mismatches_separate",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence=(
                        "A" * 99
                        + "T"
                        + "A" * 99
                        + "R"
                        + "A" * 70
                        + "G" * 199
                        + "T"
                        + "G" * 76
                    ),
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence=(
                        "A" * 99
                        + "T"
                        + "A" * 99
                        + "G"
                        + "A" * 70
                        + "G" * 99
                        + "Y"
                        + "G" * 176
                    ),
                ),
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="C" * 4 + "A" * 266 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 268 + "C" * 3 + "G" * 275,
                ),
            ],
            [
                {"index": 100, "observed_base": "A", "expected_bases": ["T"]},
                {"index": 200, "observed_base": "A", "expected_bases": ["G", "R"]},
                {"index": 269, "observed_base": "A", "expected_bases": ["C"]},
                {"index": 270, "observed_base": "A", "expected_bases": ["C"]},
                {"index": 271, "observed_base": "G", "expected_bases": ["C"]},
                {"index": 370, "observed_base": "G", "expected_bases": ["Y"]},
                {"index": 470, "observed_base": "G", "expected_bases": ["T"]},
            ],
            id="typical_case",
        ),
    ],
)
def test_interpretation_serializer_get_mismatches(
    interp: Interpretation,
    matching_allele_pairs: list[DbMatchingAllelePair],
    expected_result: list[SerializedCombinedMismatch],
):
    for matching_ap in matching_allele_pairs:
        matching_ap.interpretation = interp
        matching_ap.save()

    int_ser = InterpretationSerializer(interp)
    assert int_ser.data["mismatches"] == expected_result


class PartialMAPDict(TypedDict):
    allele_1: str
    allele_2: str


class PartialCombinedMatchDict(TypedDict):
    sequence: str
    mismatches: dict[int, MismatchDict]
    matches: list[PartialMAPDict]


@pytest.mark.parametrize(
    "matching_allele_pairs, mismatch_tolerances, expected_result",
    [
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),
            ],
            [0, 1, 5],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
            ],
            id="single_match_no_mismatches",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "G" * 276,
                ),
            ],
            [0, 1, 2, 5],
            [
                {
                    "sequence": "A" * 99 + "T" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
            ],
            id="single_match_one_mismatch",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
            ],
            [0, 1, 2, 5],
            [
                {
                    "sequence": "A" * 99 + "T" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
            ],
            id="two_matches_in_order",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "G" * 276,
                ),
            ],
            [0, 1, 2, 5],
            [
                {
                    "sequence": "A" * 99 + "T" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
            ],
            id="two_matches_out_of_order",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                ),
            ],
            [2, 3, 5],
            [
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "T",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
            ],
            id="two_matches_sorted_by_mismatch_count_in_order",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
            ],
            [2, 3, 5],
            [
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "T",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
            ],
            id="two_matches_sorted_by_mismatch_count_out_of_order",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
            ],
            [0, 1],
            [
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
            ],
            id="two_matches_only_best_or_under_threshold_reported",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                ),  # 2 mismatches
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "T" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
            ],
            [3, 4, 10],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "C" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "C",
                        },
                    },
                    "matches": [{"allele_1": "B*24:01:01", "allele_2": "B*25:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "T",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "C" + "A" * 170 + "T" * 2 + "G" * 274,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "C",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "T",
                        },
                        272: {
                            "index": 272,
                            "sequence_base": "G",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*20:01:01", "allele_2": "B*21:02:02"}],
                },
            ],
            id="typical_case_no_collisions_high_threshold",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                ),  # 2 mismatches
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "T" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
            ],
            [2],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "C" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "C",
                        },
                    },
                    "matches": [{"allele_1": "B*24:01:01", "allele_2": "B*25:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "T",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "T",
                        },
                    },
                    "matches": [{"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"}],
                },
            ],
            id="typical_case_no_collisions_one_over_threshold",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                ),  # 2 mismatches
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "T" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
            ],
            [1],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "C" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "C",
                        },
                    },
                    "matches": [{"allele_1": "B*24:01:01", "allele_2": "B*25:02:02"}],
                },
            ],
            id="typical_case_no_collisions_two_over_threshold",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "T" + "A" * 170 + "T" + "G" * 275,
                ),  # 2 mismatches
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "T" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "C" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
            ],
            [0],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
            ],
            id="typical_case_no_collisions_all_but_best_over_threshold",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
            ],
            [1, 2, 5],
            [
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {"index": 100, "sequence_base": "A", "standard_base": "R"}
                    },
                    "matches": [
                        {"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"},
                        {"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"},
                    ],
                },
            ],
            id="two_matches_merged_no_reordering",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
            ],
            [1, 2, 5],
            [
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {"index": 100, "sequence_base": "A", "standard_base": "R"}
                    },
                    "matches": [
                        {"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"},
                        {"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"},
                    ],
                },
            ],
            id="two_matches_merged_reordering_needed",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                ),
            ],
            [2, 3, 5],
            [
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                    "mismatches": {
                        100: {"index": 100, "sequence_base": "A", "standard_base": "R"},
                        271: {"index": 271, "sequence_base": "G", "standard_base": "Y"},
                    },
                    "matches": [
                        {"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"},
                        {"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"},
                        {"allele_1": "B*20:01:01", "allele_2": "B*21:02:02"},
                    ],
                },
            ],
            id="several_pairs_merged_typical_case",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*10:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "R" + "G" * 275,
                ),
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "R" + "G" * 275,
                ),
            ],
            [2, 3, 5],
            [
                {
                    "sequence": "A" * 99 + "Y" + "A" * 170 + "R" + "G" * 275,
                    "mismatches": {
                        100: {"index": 100, "sequence_base": "A", "standard_base": "Y"},
                        271: {"index": 271, "sequence_base": "G", "standard_base": "R"},
                    },
                    "matches": [
                        {"allele_1": "B*10:01:01", "allele_2": "B*23:02:02"},
                        {"allele_1": "B*24:01:01", "allele_2": "B*25:02:02"},
                    ],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "Y" + "G" * 275,
                    "mismatches": {
                        100: {"index": 100, "sequence_base": "A", "standard_base": "R"},
                        271: {"index": 271, "sequence_base": "G", "standard_base": "Y"},
                    },
                    "matches": [
                        {"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"},
                        {"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"},
                        {"allele_1": "B*20:01:01", "allele_2": "B*21:02:02"},
                    ],
                },
            ],
            id="first_allele_pair_used_for_sorting_result",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, two of the below identical
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*10:01:01",
                    allele_2="B*11:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*24:01:01 - B*25:02:02
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*21:10:01",
                    allele_2="B*38:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*10:01:01 - B*11:02:02
                DbMatchingAllelePair(
                    allele_1="B*35:01:01",
                    allele_2="B*36:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
            ],
            [3, 4, 10],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "Y" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "Y",
                        },
                    },
                    "matches": [
                        {"allele_1": "B*10:01:01", "allele_2": "B*11:02:02"},
                        {"allele_1": "B*24:01:01", "allele_2": "B*25:02:02"},
                    ],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "R",
                        },
                    },
                    "matches": [
                        {"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"},
                        {"allele_1": "B*21:10:01", "allele_2": "B*38:02:02"},
                        {"allele_1": "B*35:01:01", "allele_2": "B*36:02:02"},
                    ],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "R" * 2 + "G" * 274,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "R",
                        },
                        272: {
                            "index": 272,
                            "sequence_base": "G",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*20:01:01", "allele_2": "B*21:02:02"}],
                },
            ],
            id="typical_case_with_collisions_high_threshold",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, two of the below identical
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*10:01:01",
                    allele_2="B*11:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*24:01:01 - B*25:02:02
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*21:10:01",
                    allele_2="B*38:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*10:01:01 - B*11:02:02
                DbMatchingAllelePair(
                    allele_1="B*35:01:01",
                    allele_2="B*36:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
            ],
            [2],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "Y" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "Y",
                        },
                    },
                    "matches": [
                        {"allele_1": "B*10:01:01", "allele_2": "B*11:02:02"},
                        {"allele_1": "B*24:01:01", "allele_2": "B*25:02:02"},
                    ],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                        271: {
                            "index": 271,
                            "sequence_base": "G",
                            "standard_base": "R",
                        },
                    },
                    "matches": [
                        {"allele_1": "B*15:01:01", "allele_2": "B*17:02:02"},
                        {"allele_1": "B*21:10:01", "allele_2": "B*38:02:02"},
                        {"allele_1": "B*35:01:01", "allele_2": "B*36:02:02"},
                    ],
                },
            ],
            id="typical_case_with_collisions_one_above_threshold",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, two of the below identical
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*10:01:01",
                    allele_2="B*11:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*24:01:01 - B*25:02:02
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*21:10:01",
                    allele_2="B*38:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*10:01:01 - B*11:02:02
                DbMatchingAllelePair(
                    allele_1="B*35:01:01",
                    allele_2="B*36:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
            ],
            [1],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
                {
                    "sequence": "A" * 99 + "Y" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "Y",
                        },
                    },
                    "matches": [
                        {"allele_1": "B*10:01:01", "allele_2": "B*11:02:02"},
                        {"allele_1": "B*24:01:01", "allele_2": "B*25:02:02"},
                    ],
                },
                {
                    "sequence": "A" * 99 + "R" + "A" * 170 + "G" * 276,
                    "mismatches": {
                        100: {
                            "index": 100,
                            "sequence_base": "A",
                            "standard_base": "R",
                        },
                    },
                    "matches": [{"allele_1": "B*18:01:01", "allele_2": "B*19:02:02"}],
                },
            ],
            id="typical_case_with_collisions_several_above_threshold",
        ),
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*17:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, two of the below identical
                DbMatchingAllelePair(
                    allele_1="B*18:01:01",
                    allele_2="B*19:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch
                DbMatchingAllelePair(
                    allele_1="B*10:01:01",
                    allele_2="B*11:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*24:01:01 - B*25:02:02
                DbMatchingAllelePair(
                    allele_1="B*20:01:01",
                    allele_2="B*21:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" * 2 + "G" * 274,
                ),  # 3 mismatches
                DbMatchingAllelePair(
                    allele_1="B*21:10:01",
                    allele_2="B*38:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
                DbMatchingAllelePair(
                    allele_1="B*22:01:01",
                    allele_2="B*23:02:02",
                    sequence="A" * 270 + "G" * 276,
                ),  # 0 mismatches
                DbMatchingAllelePair(
                    allele_1="B*24:01:01",
                    allele_2="B*25:02:02",
                    sequence="A" * 99 + "Y" + "A" * 170 + "G" * 276,
                ),  # 1 mismatch, identical to B*10:01:01 - B*11:02:02
                DbMatchingAllelePair(
                    allele_1="B*35:01:01",
                    allele_2="B*36:02:02",
                    sequence="A" * 99 + "R" + "A" * 170 + "R" + "G" * 275,
                ),  # 2 mismatches, identical to B*15:01:01 - B*17:02:02
            ],
            [0],
            [
                {
                    "sequence": "A" * 270 + "G" * 276,
                    "mismatches": {},
                    "matches": [{"allele_1": "B*22:01:01", "allele_2": "B*23:02:02"}],
                },
            ],
            id="typical_case_with_collisions_only_best_match",
        ),
    ],
)
def test_interpretation_serializer_get_combined_matches(
    interp: Interpretation,
    matching_allele_pairs: list[DbMatchingAllelePair],
    mismatch_tolerances: list[int],
    expected_result: list[PartialCombinedMatchDict],
):
    for matching_ap in matching_allele_pairs:
        matching_ap.interpretation = interp
        matching_ap.save()

    for mt in mismatch_tolerances:
        interp.mismatch_tolerance = mt
        interp.save()

        int_ser = InterpretationSerializer(interp)

        for expected_result_entry, result_entry in zip(
            expected_result, int_ser.data["combined_matches"], strict=True
        ):
            for field in ("sequence", "mismatches"):
                assert result_entry[field] == expected_result_entry[field]
            assert result_entry["mismatch_count"] == len(
                expected_result_entry["mismatches"]
            )
            print(f"FOOOOOO {expected_result_entry['matches']}")
            print(f"BAAAAAR {result_entry['matches']}")
            for expected_match, match in zip(
                expected_result_entry["matches"], result_entry["matches"], strict=True
            ):
                assert expected_match["allele_1"] == match["allele_1"]
                assert expected_match["allele_2"] == match["allele_2"]
                assert expected_result_entry["mismatches"] == match["mismatches"]
                assert expected_result_entry["sequence"] == match["sequence"]
