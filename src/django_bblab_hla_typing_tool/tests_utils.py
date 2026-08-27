from typing import Final

import pytest
from Bio.Seq import MutableSeq, Seq
from Bio.SeqIO import SeqRecord
from hla_algorithm.models import (
    HLACombinedStandard,
    HLAInterpretation,
    HLAMatchDetails,
    HLAMismatch,
    HLAProteinPair,
    HLASequence,
    HLAStandard,
)
from hla_algorithm.utils import EXON_NAME, HLA_LOCUS, HLARawStandard, nuc2bin

from .utils import (
    HLAInterpretationRow,
    MatchingAllelePairRow,
    PairExonsHelperResult,
    PairExonsResult,
    pair_exons,
    pair_exons_helper,
)

# Copy-pasted from the test suite (hla_algorithm_test.py) in the HLA algorithm
# repo (v1.1.0).
HLA_STANDARDS: dict[HLA_LOCUS, HLARawStandard] = {
    "A": HLARawStandard(
        allele="A*01:01:01G",
        exon2=(
            "GCTCCCACTCCATGAGGTATTTCTTCACATCCGTGTCCCGGCCCGGCCGCGGGGAGCCCCGCTTCATCGCCGT"
            "GGGCTACGTGGACGACACGCAGTTCGTGCGGTTCGACAGCGACGCCGCGAGCCAGAAGATGGAGCCGCGGGCG"
            "CCGTGGATAGAGCAGGAGGGGCCGGAGTATTGGGACCAGGAGACACGGAATATGAAGGCCCACTCACAGACTG"
            "ACCGAGCGAACCTGGGGACCCTGCGCGGCTACTACAACCAGAGCGAGGACG"
        ),
        exon3=(
            "GTTCTCACACCATCCAGATAATGTATGGCTGCGACGTGGGGCCGGACGGGCGCTTCCTCCGCGGGTACCGGCA"
            "GGACGCCTACGACGGCAAGGATTACATCGCCCTGAACGAGGACCTGCGCTCTTGGACCGCGGCGGACATGGCA"
            "GCTCAGATCACCAAGCGCAAGTGGGAGGCGGTCCATGCGGCGGAGCAGCGGAGAGTCTACCTGGAGGGCCGGT"
            "GCGTGGACGGGCTCCGCAGATACCTGGAGAACGGGAAGGAGACGCTGCAGCGCACGG"
        ),
    ),
    "B": HLARawStandard(
        allele="B*07:02:01G",
        exon2=(
            "GCTCCCACTCCATGAGGTATTTCTACACCTCCGTGTCCCGGCCCGGCCGCGGGGAGCCCCGCTTCATCTCAGT"
            "GGGCTACGTGGACGACACCCAGTTCGTGAGGTTCGACAGCGACGCCGCGAGTCCGAGAGAGGAGCCGCGGGCG"
            "CCGTGGATAGAGCAGGAGGGGCCGGAGTATTGGGACCGGAACACACAGATCTACAAGGCCCAGGCACAGACTG"
            "ACCGAGAGAGCCTGCGGAACCTGCGCGGCTACTACAACCAGAGCGAGGCCG"
        ),
        exon3=(
            "GGTCTCACACCCTCCAGAGCATGTACGGCTGCGACGTGGGGCCGGACGGGCGCCTCCTCCGCGGGCATGACCA"
            "GTACGCCTACGACGGCAAGGATTACATCGCCCTGAACGAGGACCTGCGCTCCTGGACCGCCGCGGACACGGCG"
            "GCTCAGATCACCCAGCGCAAGTGGGAGGCGGCCCGTGAGGCGGAGCAGCGGAGAGCCTACCTGGAGGGCGAGT"
            "GCGTGGAGTGGCTCCGCAGATACCTGGAGAACGGGAAGGACAAGCTGGAGCGCGCTG"
        ),
    ),
    "C": HLARawStandard(
        allele="C*01:02:01G",
        exon2=(
            "GCTCCCACTCCATGAAGTATTTCTTCACATCCGTGTCCCGGCCTGGCCGCGGAGAGCCCCGCTTCATCTCAGT"
            "GGGCTACGTGGACGACACGCAGTTCGTGCGGTTCGACAGCGACGCCGCGAGTCCGAGAGGGGAGCCGCGGGCG"
            "CCGTGGGTGGAGCAGGAGGGGCCGGAGTATTGGGACCGGGAGACACAGAAGTACAAGCGCCAGGCACAGACTG"
            "ACCGAGTGAGCCTGCGGAACCTGCGCGGCTACTACAACCAGAGCGAGGCCG"
        ),
        exon3=(
            "GGTCTCACACCCTCCAGTGGATGTGTGGCTGCGACCTGGGGCCCGACGGGCGCCTCCTCCGCGGGTATGACCA"
            "GTACGCCTACGACGGCAAGGATTACATCGCCCTGAACGAGGACCTGCGCTCCTGGACCGCCGCGGACACCGCG"
            "GCTCAGATCACCCAGCGCAAGTGGGAGGCGGCCCGTGAGGCGGAGCAGCGGAGAGCCTACCTGGAGGGCACGT"
            "GCGTGGAGTGGCTCCGCAGATACCTGGAGAACGGGAAGGAGACGCTGCAGCGCGCGG"
        ),
    ),
}


# Copy-pasted from interpret_from_json_lib_test.py in the HLA algorithm repo as
# well (v1.1.0).
def dummy_hla_sequence(locus: HLA_LOCUS) -> HLASequence:
    return HLASequence(
        two=(2, 2, 1, 2),  # "CCAC"
        intron=(),
        three=(1, 4, 4, 2, 8),  # "AGGCT"
        name="dummy_seq",
        locus=locus,
        num_sequences_used=1,
    )


DUMMY_FREQUENCIES: Final[dict[HLAProteinPair, int]] = {
    HLAProteinPair(
        first_field_1="01",
        first_field_2="01",
        second_field_1="02",
        second_field_2="02",
    ): 150,
    HLAProteinPair(
        first_field_1="10",
        first_field_2="01",
        second_field_1="20",
        second_field_2="02",
    ): 1500,
}


@pytest.mark.parametrize(
    (
        "sr, unmatched, expected_id, expected_is_exon, expected_matched, "
        "expected_exon2, expected_exon3, expected_unmatched"
    ),
    [
        pytest.param(
            SeqRecord(id="fullseq1", seq=Seq("ACGT")),
            {"exon2": {}, "exon3": {}},
            "fullseq1",
            False,
            False,
            "",
            "",
            {"exon2": {}, "exon3": {}},
            id="full_seq_no_possible_matches",
        ),
        pytest.param(
            SeqRecord(id="fullseq1", seq=Seq("ACGT")),
            {
                "exon2": {"E1_exon2": Seq("CCC")},
                "exon3": {},
            },
            "fullseq1",
            False,
            False,
            "",
            "",
            {
                "exon2": {"E1_exon2": Seq("CCC")},
                "exon3": {},
            },
            id="full_seq_one_rejected_exon2_match",
        ),
        pytest.param(
            SeqRecord(id="fullseq1", seq=Seq("ACGT")),
            {
                "exon2": {},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            "fullseq1",
            False,
            False,
            "",
            "",
            {
                "exon2": {},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            id="full_seq_one_rejected_exon3_match",
        ),
        pytest.param(
            SeqRecord(id="fullseq1", seq=Seq("ACGT")),
            {
                "exon2": {"E1_exon2": Seq("ATA")},
                "exon3": {"E2_exon3": Seq("CCC")},
            },
            "fullseq1",
            False,
            False,
            "",
            "",
            {
                "exon2": {"E1_exon2": Seq("ATA")},
                "exon3": {"E2_exon3": Seq("CCC")},
            },
            id="full_seq_one_rejected_exon2_and_exon3_match",
        ),
        pytest.param(
            SeqRecord(id="E1", seq=Seq("ACGT")),
            {
                "exon2": {"E1_exon2": Seq("ATA")},
                "exon3": {},
            },
            "E1",
            False,
            False,
            "",
            "",
            {
                "exon2": {"E1_exon2": Seq("ATA")},
                "exon3": {},
            },
            id="full_seq_does_not_match_unmatched_exon2",
        ),
        pytest.param(
            SeqRecord(id="E1", seq=Seq("ACGT")),
            {
                "exon2": {},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            "E1",
            False,
            False,
            "",
            "",
            {
                "exon2": {},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            id="full_seq_does_not_match_unmatched_exon3",
        ),
        pytest.param(
            SeqRecord(id="E1", seq=Seq("ACGT")),
            {
                "exon2": {"E1_exon2": Seq("ATA")},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            "E1",
            False,
            False,
            "",
            "",
            {
                "exon2": {"E1_exon2": Seq("ATA")},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            id="full_seq_does_not_match_unmatched_exon2_or_exon_3",
        ),
        # exon2 tests:
        pytest.param(
            SeqRecord(id="E1_exon2", seq=Seq("ACGT")),
            {"exon2": {}, "exon3": {}},
            "E1",
            True,
            False,
            "",
            "",
            {
                "exon2": {"E1_exon2": Seq("ACGT")},
                "exon3": {},
            },
            id="exon2_unmatched_added_to_empty_dict",
        ),
        pytest.param(
            SeqRecord(id="E1_exon2", seq=Seq("ACGT")),
            {
                "exon2": {"E2_exon2": Seq("CCC")},
                "exon3": {},
            },
            "E1",
            True,
            False,
            "",
            "",
            {
                "exon2": {
                    "E1_exon2": Seq("ACGT"),
                    "E2_exon2": Seq("CCC"),
                },
                "exon3": {},
            },
            id="exon2_unmatched_added_to_nonempty_dict",
        ),
        pytest.param(
            SeqRecord(id="E1_exon2", seq=Seq("ACGT")),
            {
                "exon2": {},
                "exon3": {"E2_exon3": Seq("CCC")},
            },
            "E1",
            True,
            False,
            "",
            "",
            {
                "exon2": {"E1_exon2": Seq("ACGT")},
                "exon3": {"E2_exon3": Seq("CCC")},
            },
            id="exon2_does_not_match",
        ),
        pytest.param(
            SeqRecord(id="E1_exon2", seq=Seq("ACGT")),
            {
                "exon2": {},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            "E1",
            True,
            True,
            "ACGT",
            "CCC",
            {"exon2": {}, "exon3": {}},
            id="exon2_match_empties_unmatched_dict",
        ),
        pytest.param(
            SeqRecord(id="E1_exon2", seq=Seq("ACGT")),
            {
                "exon2": {"E3_exon2": Seq("GCC")},
                "exon3": {"E1_exon3": Seq("CCC")},
            },
            "E1",
            True,
            True,
            "ACGT",
            "CCC",
            {
                "exon2": {"E3_exon2": Seq("GCC")},
                "exon3": {},
            },
            id="exon2_match_leaves_other_unmatched_undisturbed",
        ),
        pytest.param(
            SeqRecord(id="E1_exon2", seq=Seq("ACGT")),
            {
                "exon2": {"E5_exon2": Seq("CCTCCC")},
                "exon3": {
                    "E1_exon3": Seq("CCC"),
                    "E7_exon3": Seq("GCC"),
                },
            },
            "E1",
            True,
            True,
            "ACGT",
            "CCC",
            {
                "exon2": {"E5_exon2": Seq("CCTCCC")},
                "exon3": {"E7_exon3": Seq("GCC")},
            },
            id="exon2_match_leaves_nonempty_unmatched_dict",
        ),
        # exon3 tests:
        pytest.param(
            SeqRecord(id="E1_exon3", seq=Seq("ACGT")),
            {"exon2": {}, "exon3": {}},
            "E1",
            True,
            False,
            "",
            "",
            {
                "exon2": {},
                "exon3": {"E1_exon3": Seq("ACGT")},
            },
            id="exon3_unmatched_added_to_empty_dict",
        ),
        pytest.param(
            SeqRecord(id="E1_exon3", seq=Seq("ACGT")),
            {
                "exon2": {},
                "exon3": {"E2_exon3": Seq("CCC")},
            },
            "E1",
            True,
            False,
            "",
            "",
            {
                "exon2": {},
                "exon3": {
                    "E1_exon3": Seq("ACGT"),
                    "E2_exon3": Seq("CCC"),
                },
            },
            id="exon3_unmatched_added_to_nonempty_dict",
        ),
        pytest.param(
            SeqRecord(id="E1_exon3", seq=Seq("ACGT")),
            {
                "exon2": {"E2_exon2": Seq("CCC")},
                "exon3": {},
            },
            "E1",
            True,
            False,
            "",
            "",
            {
                "exon2": {"E2_exon2": Seq("CCC")},
                "exon3": {"E1_exon3": Seq("ACGT")},
            },
            id="exon3_does_not_match",
        ),
        pytest.param(
            SeqRecord(id="E1_exon3", seq=Seq("ACGT")),
            {
                "exon2": {"E1_exon2": Seq("CCC")},
                "exon3": {},
            },
            "E1",
            True,
            True,
            "CCC",
            "ACGT",
            {"exon2": {}, "exon3": {}},
            id="exon3_match_empties_unmatched_dict",
        ),
        pytest.param(
            SeqRecord(id="E1_exon3", seq=Seq("ACGT")),
            {
                "exon2": {"E1_exon2": Seq("GCC")},
                "exon3": {"E3_exon3": Seq("CCC")},
            },
            "E1",
            True,
            True,
            "GCC",
            "ACGT",
            {
                "exon2": {},
                "exon3": {"E3_exon3": Seq("CCC")},
            },
            id="exon3_match_leaves_other_unmatched_undisturbed",
        ),
        pytest.param(
            SeqRecord(id="E1_exon3", seq=Seq("ACGT")),
            {
                "exon2": {
                    "E1_exon2": Seq("CCC"),
                    "E7_exon2": Seq("GCC"),
                },
                "exon3": {"E5_exon3": Seq("CCTCCC")},
            },
            "E1",
            True,
            True,
            "CCC",
            "ACGT",
            {
                "exon2": {"E7_exon2": Seq("GCC")},
                "exon3": {"E5_exon3": Seq("CCTCCC")},
            },
            id="exon3_match_leaves_nonempty_unmatched_dict",
        ),
    ],
)
def test_pair_exons_helper(
    sr: SeqRecord,
    unmatched: dict[EXON_NAME, dict[str, Seq | MutableSeq | None]],
    expected_id: str,
    expected_is_exon: bool,
    expected_matched: bool,
    expected_exon2: str,
    expected_exon3: str,
    expected_unmatched: dict[EXON_NAME, dict[str, Seq]],
):
    result: PairExonsHelperResult = pair_exons_helper(sr, unmatched)
    assert result.identifier == expected_id
    assert result.is_exon == expected_is_exon
    assert result.matched == expected_matched
    assert result.exon2 == expected_exon2
    assert result.exon3 == expected_exon3
    assert unmatched == expected_unmatched


@pytest.mark.parametrize(
    "sequence_records, locus, expected_result",
    [
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["C"].exon2
                        + "A" * 100
                        + "Z"
                        + "A" * 140
                        + HLA_STANDARDS["C"].exon3,
                    ),
                    id="E1",
                ),
            ],
            "C",
            PairExonsResult(
                matched_sequences=[],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=["E1"],
            ),
            id="base_check_fails",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["A"].exon2 + "A" * 241 + HLA_STANDARDS["A"].exon3
                    ),
                    id="E1",
                )
            ],
            "A",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["A"].exon2),
                        intron=nuc2bin("A" * 241),
                        three=nuc2bin(HLA_STANDARDS["A"].exon3),
                        name="E1",
                        locus="A",
                        num_sequences_used=1,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="single_full_sequence",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["A"].exon2 + "A" * 1000 + HLA_STANDARDS["A"].exon3
                    ),  # too long
                    id="E1",
                )
            ],
            "A",
            PairExonsResult(
                matched_sequences=[],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[("E1", 270 + 1000 + 276)],
                invalid_bases=[],
            ),
            id="locus_a_length_check_fails",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["B"].exon2 + "A" * 241 + HLA_STANDARDS["B"].exon3,
                    ),
                    id="E1",
                )
            ],
            "B",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2),
                        intron=nuc2bin("A" * 241),
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E1",
                        locus="B",
                        num_sequences_used=1,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="locus_b_single_full_sequence_min_length",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["B"].exon2 + "A" * 250 + HLA_STANDARDS["B"].exon3
                    ),
                    id="E1",
                )
            ],
            "B",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2),
                        intron=nuc2bin("A" * 250),
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E1",
                        locus="B",
                        num_sequences_used=1,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="locus_b_single_full_sequence_max_length",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["B"].exon2 + "A" * 245 + HLA_STANDARDS["B"].exon3
                    ),
                    id="E1",
                )
            ],
            "B",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2),
                        intron=nuc2bin("A" * 245),
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E1",
                        locus="B",
                        num_sequences_used=1,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="locus_b_single_full_sequence_middle_of_length_range",
        ),
        pytest.param(
            [SeqRecord(Seq(HLA_STANDARDS["B"].exon2), id="E1_exon2")],
            "B",
            PairExonsResult(
                matched_sequences=[],
                unmatched_exon2={"E1_exon2": Seq(HLA_STANDARDS["B"].exon2)},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="locus_b_single_exon2_sequence",
        ),
        pytest.param(
            [SeqRecord(Seq(HLA_STANDARDS["B"].exon3), id="E1_exon3")],
            "B",
            PairExonsResult(
                matched_sequences=[],
                unmatched_exon2={},
                unmatched_exon3={"E1_exon3": Seq(HLA_STANDARDS["B"].exon3)},
                bad_length=[],
                invalid_bases=[],
            ),
            id="locus_b_single_exon3_sequence",
        ),
        pytest.param(
            [
                SeqRecord(Seq(HLA_STANDARDS["B"].exon2), id="E1_exon2"),
                SeqRecord(Seq(HLA_STANDARDS["B"].exon3), id="E1_exon3"),
            ],
            "B",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2),
                        intron=(),
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E1",
                        locus="B",
                        num_sequences_used=2,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="locus_b_one_properly_paired_sequence_exon2_first",
        ),
        pytest.param(
            [
                SeqRecord(Seq(HLA_STANDARDS["B"].exon3), id="E1_exon3"),
                SeqRecord(Seq(HLA_STANDARDS["B"].exon2), id="E1_exon2"),
            ],
            "B",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2),
                        intron=(),
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E1",
                        locus="B",
                        num_sequences_used=2,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="locus_b_one_properly_paired_sequence_exon3_first",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(HLA_STANDARDS["B"].exon2[0:100]),  # too short
                    id="E1_exon2",
                )
            ],
            "B",
            PairExonsResult(
                matched_sequences=[],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[("E1_exon2", 100)],
                invalid_bases=[],
            ),
            id="locus_b_exon2_failed_length_check",
        ),
        pytest.param(
            [
                SeqRecord(Seq(HLA_STANDARDS["C"].exon2[0:250]), id="E1_exon2_short"),
                SeqRecord(Seq(HLA_STANDARDS["C"].exon3), id="E1_exon3"),
            ],
            "C",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["C"].exon2[0:250] + "N" * 20),
                        intron=(),
                        three=nuc2bin(HLA_STANDARDS["C"].exon3),
                        name="E1",
                        locus="C",
                        num_sequences_used=2,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="exon2_properly_padded",
        ),
        pytest.param(
            [
                SeqRecord(Seq(HLA_STANDARDS["C"].exon2), id="E1_exon2"),
                SeqRecord(Seq(HLA_STANDARDS["C"].exon3[0:270]), id="E1_exon3_short"),
            ],
            "C",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["C"].exon2),
                        intron=(),
                        three=nuc2bin(HLA_STANDARDS["C"].exon3[0:270] + "N" * 6),
                        name="E1",
                        locus="C",
                        num_sequences_used=2,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="exon3_properly_padded",
        ),
        pytest.param(
            [
                SeqRecord(Seq(HLA_STANDARDS["C"].exon2[0:250]), id="E1_exon2_short"),
                SeqRecord(Seq(HLA_STANDARDS["C"].exon3[0:270]), id="E1_exon3_short"),
            ],
            "C",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["C"].exon2[0:250] + "N" * 20),
                        intron=(),
                        three=nuc2bin(HLA_STANDARDS["C"].exon3[0:270] + "N" * 6),
                        name="E1",
                        locus="C",
                        num_sequences_used=2,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="both_exons_properly_padded",
        ),
        pytest.param(
            [
                SeqRecord(Seq(HLA_STANDARDS["B"].exon2[0:250]), id="E1_exon2_short"),
            ],
            "B",
            PairExonsResult(
                matched_sequences=[],
                unmatched_exon2={
                    "E1_exon2_short": Seq(HLA_STANDARDS["B"].exon2[0:250])
                },
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="unmatched_exon2_not_padded",
        ),
        pytest.param(
            [
                SeqRecord(Seq(HLA_STANDARDS["B"].exon3[0:250]), id="E1_exon3_short"),
            ],
            "B",
            PairExonsResult(
                matched_sequences=[],
                unmatched_exon2={},
                unmatched_exon3={
                    "E1_exon3_short": Seq(HLA_STANDARDS["B"].exon3[0:250])
                },
                bad_length=[],
                invalid_bases=[],
            ),
            id="unmatched_exon3_not_padded",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["B"].exon2[15:]
                        + "A" * 241
                        + HLA_STANDARDS["B"].exon3[0:265],
                    ),
                    id="E1_full_short",
                ),
            ],
            "B",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin("N" * 15 + HLA_STANDARDS["B"].exon2[15:]),
                        intron=(1,) * 241,
                        three=nuc2bin(HLA_STANDARDS["B"].exon3[0:265] + "N" * 11),
                        name="E1_full_short",
                        locus="B",
                        num_sequences_used=1,
                    ),
                ],
                unmatched_exon2={},
                unmatched_exon3={},
                bad_length=[],
                invalid_bases=[],
            ),
            id="short_full_sequence_properly_padded",
        ),
        pytest.param(
            [
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["B"].exon2[15:]
                        + "A" * 241
                        + HLA_STANDARDS["B"].exon3[0:265]
                    ),
                    id="E1_full_short",
                ),
                SeqRecord(Seq(HLA_STANDARDS["B"].exon2[0:250]), id="E2_exon2_short"),
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["B"].exon2[15:]
                        + "A" * 241
                        + HLA_STANDARDS["B"].exon3  # wrong length
                    ),
                    id="E3_full",
                ),
                SeqRecord(Seq(HLA_STANDARDS["B"].exon3), id="E2_exon3"),
                SeqRecord(
                    Seq(
                        HLA_STANDARDS["B"].exon2 + "A" * 241 + HLA_STANDARDS["B"].exon3
                    ),
                    id="E4_full",
                ),
                SeqRecord(
                    Seq(HLA_STANDARDS["B"].exon3[0:200]),  # wrong length
                    id="E5_exon3",
                ),
                SeqRecord(Seq(HLA_STANDARDS["B"].exon2), id="E6_exon2"),
                SeqRecord(
                    Seq(HLA_STANDARDS["B"].exon2),
                    id="E5_exon2",  # will go unmatched
                ),
                SeqRecord(Seq(HLA_STANDARDS["B"].exon3), id="E6_exon3"),
                SeqRecord(Seq("A" * 270), id="E7_exon3_short"),
                SeqRecord(
                    Seq("A" * 100 + "Z" + "A" * 169),  # bad base
                    id="E8_exon2",
                ),
            ],
            "B",
            PairExonsResult(
                matched_sequences=[
                    HLASequence(
                        two=nuc2bin("N" * 15 + HLA_STANDARDS["B"].exon2[15:]),
                        intron=(1,) * 241,
                        three=nuc2bin(HLA_STANDARDS["B"].exon3[0:265] + "N" * 11),
                        name="E1_full_short",
                        locus="B",
                        num_sequences_used=1,
                    ),
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2[0:250] + "N" * 20),
                        intron=(),
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E2",
                        locus="B",
                        num_sequences_used=2,
                    ),
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2),
                        intron=(1,) * 241,
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E4_full",
                        locus="B",
                        num_sequences_used=1,
                    ),
                    HLASequence(
                        two=nuc2bin(HLA_STANDARDS["B"].exon2),
                        intron=(),
                        three=nuc2bin(HLA_STANDARDS["B"].exon3),
                        name="E6",
                        locus="B",
                        num_sequences_used=2,
                    ),
                ],
                unmatched_exon2={"E5_exon2": Seq(HLA_STANDARDS["B"].exon2)},
                unmatched_exon3={"E7_exon3_short": Seq("A" * 270)},
                bad_length=[("E3_full", 255 + 241 + 276), ("E5_exon3", 200)],
                invalid_bases=["E8_exon2"],
            ),
            id="typical_case",
        ),
    ],
)
def test_pair_exons(
    sequence_records: list[SeqRecord],
    locus: HLA_LOCUS,
    expected_result: PairExonsResult,
    # expected_paired: list[HLASequence],
    # expected_unmatched_exon2: dict[str, Seq],
    # expected_unmatched_exon3: dict[str, Seq],
):
    current_standard: HLARawStandard = HLA_STANDARDS[locus]
    fake_standard: HLAStandard = HLAStandard(
        allele=current_standard.allele,
        two=nuc2bin(current_standard.exon2),
        three=nuc2bin(current_standard.exon3),
    )
    result: PairExonsResult = pair_exons(sequence_records, locus, fake_standard)
    assert expected_result == result


@pytest.mark.parametrize(
    "hla_sequence, matches, allele_frequencies, expected_result",
    [
        pytest.param(
            dummy_hla_sequence("B"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("B*01:01:01", "B*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                    ]
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:15", "B*20:02:03"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=150, sequence_base="R", standard_base="C"),
                    ]
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:10", "B*20:22:20"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=45, sequence_base="T", standard_base="C"),
                        HLAMismatch(index=57, sequence_base="R", standard_base="Y"),
                        HLAMismatch(index=122, sequence_base="R", standard_base="G"),
                    ]
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("B*10:01:10", "B*20:01"),
                        ("B*10:01:10", "B*111:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=175, sequence_base="Y", standard_base="C"),
                    ]
                ),
            },
            DUMMY_FREQUENCIES,
            HLAInterpretationRow(
                enum="dummy_seq",
                alleles_clean="B*10:01 - B*20",
                alleles=(
                    "B*01:01:01 - B*02:02:02;B*10:01:10 - B*20:01;"
                    "B*10:01:10 - B*111:22:22;B*10:01:15 - B*20:02:03"
                ),
                ambiguous=1,
                homozygous=0,
                mismatch_count=1,
                mismatches="100:A->T;150:R->C;175:Y->C",
                exon2="CCAC",
                intron="",
                exon3="AGGCT",
            ),
            id="no_colliding_mismatches",
        ),
        pytest.param(
            dummy_hla_sequence("A"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("A*01:01:01", "A*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=50, sequence_base="A", standard_base="R"),
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:15", "A*20:02:03"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=75, sequence_base="R", standard_base="G"),
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:10", "A*20:22:20"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=45, sequence_base="T", standard_base="C"),
                        HLAMismatch(index=57, sequence_base="R", standard_base="Y"),
                        HLAMismatch(index=122, sequence_base="R", standard_base="G"),
                    ]
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("A*10:01:10", "A*20:01"),
                        ("A*10:01:10", "A*22:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                    ],
                ),
            },
            DUMMY_FREQUENCIES,
            HLAInterpretationRow(
                enum="dummy_seq",
                alleles_clean="A*10:01 - A*20",
                alleles=(
                    "A*01:01:01 - A*02:02:02;A*10:01:10 - A*20:01;"
                    "A*10:01:10 - A*22:22:22;A*10:01:15 - A*20:02:03"
                ),
                ambiguous=1,
                homozygous=0,
                mismatch_count=2,
                mismatches="50:A->R;75:R->G;100:A->T;150:T->G",
                exon2="CCAC",
                intron="",
                exon3="AGGCT",
            ),
            id="one_colliding_identical_mismatch",
        ),
        pytest.param(
            dummy_hla_sequence("C"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("C*01:01:01", "C*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=150, sequence_base="T", standard_base="R"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("C*10:01:15", "C*20:02:03"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                        HLAMismatch(index=150, sequence_base="T", standard_base="Y"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("C*10:01:10", "C*20:22:20"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                        HLAMismatch(index=200, sequence_base="R", standard_base="Y"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("C*10:01:10", "C*20:01"),
                        ("C*10:01:10", "C*22:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                    ],
                ),
            },
            DUMMY_FREQUENCIES,
            HLAInterpretationRow(
                enum="dummy_seq",
                alleles_clean="C*01:01:01 - C*02:02:02",
                alleles=(
                    "C*01:01:01 - C*02:02:02;C*10:01:10 - C*20:01;"
                    "C*10:01:10 - C*22:22:22"
                ),
                ambiguous=1,
                homozygous=0,
                mismatch_count=1,
                mismatches="150:T->G/R",
                exon2="CCAC",
                intron="",
                exon3="AGGCT",
            ),
            id="one_colliding_non_identical_mismatch",
        ),
        pytest.param(
            dummy_hla_sequence("B"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("B*01:01:01", "B*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=75, sequence_base="A", standard_base="G"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:15", "B*20:02:03"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:10", "B*20:22:20"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=150, sequence_base="T", standard_base="R"),
                        HLAMismatch(index=250, sequence_base="T", standard_base="R"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("B*10:01:10", "B*20:01"),
                        ("B*10:01:10", "B*22:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                    ],
                ),
            },
            DUMMY_FREQUENCIES,
            HLAInterpretationRow(
                enum="dummy_seq",
                alleles_clean="B*10:01 - B*20",
                alleles=(
                    "B*01:01:01 - B*02:02:02;B*10:01:10 - B*20:01;"
                    "B*10:01:10 - B*22:22:22;B*10:01:15 - B*20:02:03"
                ),
                ambiguous=1,
                homozygous=0,
                mismatch_count=1,
                mismatches="75:A->G;100:A->T;150:T->G",
                exon2="CCAC",
                intron="",
                exon3="AGGCT",
            ),
            id="collision_in_non_best_match_ignored",
        ),
        pytest.param(
            dummy_hla_sequence("B"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("B*01:01:01", "B*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:15", "B*20:02:03"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="C"),
                        HLAMismatch(index=175, sequence_base="G", standard_base="T"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:10", "B*20:22:20"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=150, sequence_base="T", standard_base="R"),
                        HLAMismatch(index=200, sequence_base="G", standard_base="T"),
                        HLAMismatch(index=225, sequence_base="G", standard_base="R"),
                        HLAMismatch(index=250, sequence_base="G", standard_base="Y"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("B*10:01:10", "B*20:01"),
                        ("B*10:01:10", "B*22:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                        HLAMismatch(index=175, sequence_base="G", standard_base="Y"),
                    ],
                ),
            },
            DUMMY_FREQUENCIES,
            HLAInterpretationRow(
                enum="dummy_seq",
                alleles_clean="B*10:01 - B*20",
                alleles=(
                    "B*01:01:01 - B*02:02:02;B*10:01:10 - B*20:01;"
                    "B*10:01:10 - B*22:22:22;B*10:01:15 - B*20:02:03"
                ),
                ambiguous=1,
                homozygous=0,
                mismatch_count=2,
                mismatches="100:A->C/T;150:T->G;175:G->T/Y",
                exon2="CCAC",
                intron="",
                exon3="AGGCT",
            ),
            id="typical_case",
        ),
    ],
)
def test_hla_interpretation_row_summary_row_good_cases(
    hla_sequence: HLASequence,
    matches: dict[HLACombinedStandard, HLAMatchDetails],
    allele_frequencies: dict[HLAProteinPair, int],
    expected_result: HLAInterpretationRow,
):
    interp: HLAInterpretation = HLAInterpretation(
        hla_sequence=hla_sequence,
        matches=matches,
        allele_frequencies=allele_frequencies,
    )
    result: HLAInterpretationRow = HLAInterpretationRow.summary_row(interp)
    assert result == expected_result


def test_hla_interpretation_row_summary_row_bad_case():
    matches: dict[HLACombinedStandard, HLAMatchDetails] = {
        HLACombinedStandard(
            standard_bin=(1, 4, 9, 4),
            possible_allele_pairs=(("B*01:01:01", "B*02:02:02"),),
        ): HLAMatchDetails(
            mismatch_count=1,
            mismatches=[
                HLAMismatch(index=100, sequence_base="A", standard_base="T"),
            ],
        ),
        HLACombinedStandard(
            standard_bin=(1, 4, 9, 2),
            possible_allele_pairs=(("B*10:01:15", "B*20:02:03"),),
        ): HLAMatchDetails(
            mismatch_count=1,
            mismatches=[
                HLAMismatch(index=100, sequence_base="C", standard_base="C"),
            ],
        ),
    }
    interp: HLAInterpretation = HLAInterpretation(
        hla_sequence=dummy_hla_sequence("B"),
        matches=matches,
        allele_frequencies=DUMMY_FREQUENCIES,
    )
    expected_error: str = (
        'In sequence "dummy_seq", different bases were reported in mismatches '
        "at position 100."
    )
    with pytest.raises(ValueError) as e:
        HLAInterpretationRow.summary_row(interp)
        assert expected_error in str(e.value)


@pytest.mark.parametrize(
    "hla_sequence, matches, raw_expected_result",
    [
        pytest.param(
            dummy_hla_sequence("A"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("A*01:01:01", "A*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:15", "A*20:02:03"),),
                ): HLAMatchDetails(mismatches=[]),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:10", "A*20:22:20"),),
                ): HLAMatchDetails(mismatches=[]),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("A*10:01:10", "A*20:01"),
                        ("A*10:01:10", "A*22:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[],
                ),
            },
            [
                ("A*01:01:01 - A*02:02:02", ""),
                ("A*10:01:10 - A*20:01|A*10:01:10 - A*22:22:22", ""),
                ("A*10:01:10 - A*20:22:20", ""),
                ("A*10:01:15 - A*20:02:03", ""),
            ],
            id="no_mismatches",
        ),
        pytest.param(
            dummy_hla_sequence("A"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("A*01:01:01", "A*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:15", "A*20:02:03"),),
                ): HLAMatchDetails(mismatches=[]),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:10", "A*20:22:20"),),
                ): HLAMatchDetails(mismatches=[]),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("A*10:01:10", "A*20:01"),
                        ("A*10:01:10", "A*22:22:22"),
                    ),
                ): HLAMatchDetails(mismatches=[]),
            },
            [
                ("A*10:01:10 - A*20:01|A*10:01:10 - A*22:22:22", ""),
                ("A*10:01:10 - A*20:22:20", ""),
                ("A*10:01:15 - A*20:02:03", ""),
                ("A*01:01:01 - A*02:02:02", "100:A->T"),
            ],
            id="one_combined_standard_with_single_mismatch",
        ),
        pytest.param(
            dummy_hla_sequence("A"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("A*01:01:01", "A*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:15", "A*20:02:03"),),
                ): HLAMatchDetails(mismatches=[]),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("A*10:01:10", "A*20:22:20"),),
                ): HLAMatchDetails(mismatches=[]),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("A*10:01:10", "A*20:01"),
                        ("A*10:01:10", "A*22:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                    ],
                ),
            },
            [
                ("A*01:01:01 - A*02:02:02", ""),
                ("A*10:01:10 - A*20:22:20", ""),
                ("A*10:01:15 - A*20:02:03", ""),
                ("A*10:01:10 - A*20:01|A*10:01:10 - A*22:22:22", "100:A->T;150:T->G"),
            ],
            id="one_combined_standard_with_two_mismatches",
        ),
        pytest.param(
            dummy_hla_sequence("B"),
            {
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 4),
                    possible_allele_pairs=(("B*01:01:01", "B*02:02:02"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(1, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:15", "B*20:02:03"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="C"),
                        HLAMismatch(index=175, sequence_base="G", standard_base="T"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 9, 2),
                    possible_allele_pairs=(("B*10:01:10", "B*20:22:20"),),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=150, sequence_base="T", standard_base="R"),
                    ],
                ),
                HLACombinedStandard(
                    standard_bin=(2, 4, 10, 2),
                    possible_allele_pairs=(
                        ("B*10:01:10", "B*20:01"),
                        ("B*10:01:10", "B*22:22:22"),
                    ),
                ): HLAMatchDetails(
                    mismatches=[
                        HLAMismatch(index=100, sequence_base="A", standard_base="T"),
                        HLAMismatch(index=150, sequence_base="T", standard_base="G"),
                        HLAMismatch(index=175, sequence_base="G", standard_base="Y"),
                    ],
                ),
            },
            [
                ("B*01:01:01 - B*02:02:02", "100:A->T"),
                ("B*10:01:10 - B*20:22:20", "150:T->R"),
                ("B*10:01:15 - B*20:02:03", "100:A->C;175:G->T"),
                (
                    "B*10:01:10 - B*20:01|B*10:01:10 - B*22:22:22",
                    "100:A->T;150:T->G;175:G->Y",
                ),
            ],
            id="typical_case",
        ),
    ],
)
def test_matching_allele_pair_row_build_rows_from_interpretation(
    hla_sequence: HLASequence,
    matches: dict[HLACombinedStandard, HLAMatchDetails],
    raw_expected_result: list[tuple[str, str]],
):
    interp: HLAInterpretation = HLAInterpretation(
        hla_sequence=hla_sequence,
        matches=matches,
        allele_frequencies={},
    )
    result: list[MatchingAllelePairRow] = (
        MatchingAllelePairRow.build_rows_from_interpretation(interp)
    )
    expected_result: list[MatchingAllelePairRow] = [
        MatchingAllelePairRow(
            allele=allele,
            mismatches=mismatches,
            exon2="CCAC",
            intron="",
            exon3="AGGCT",
        )
        for allele, mismatches in raw_expected_result
    ]
    assert result == expected_result
