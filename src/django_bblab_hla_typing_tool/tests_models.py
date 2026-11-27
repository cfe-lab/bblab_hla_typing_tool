from contextlib import nullcontext
from datetime import datetime
from typing import Literal
from zoneinfo import ZoneInfo

import pytest
from django.core.exceptions import ValidationError
from hla_algorithm.hla_algorithm import HLAAlgorithm
from hla_algorithm.models import (
    AllelePairs,
    HLACombinedStandard,
    HLAInterpretation,
    HLAMatchDetails,
    HLAMismatch,
    HLAProteinPair,
    HLASequence,
    MatchingAllelePair,
)
from hla_algorithm.utils import HLA_LOCUS

from .models import (
    BadLengthSample,
    DbMatchingAllelePair,
    Interpretation,
    Run,
    SampleWithInvalidBases,
    UnmatchedExon2,
    UnmatchedExon3,
)

INTERPRETATION_STATUS = Literal[
    "PENDING",
    "RUNNING",
    "COMPLETE",
    "FAILED",
    "NO_MATCHING_STANDARDS",
    "STOPPED",
]


@pytest.mark.parametrize(
    (
        "mode, locus, unmatched_exon2s, unmatched_exon3s, bad_length_samples, "
        "samples_with_invalid_bases, interpretations, failed, failure_reason"
    ),
    [
        pytest.param(
            "batch",
            "A",
            [UnmatchedExon2(name="E1_exon2")],
            [UnmatchedExon3(name="E2_exon3"), UnmatchedExon3(name="E3_exon3")],
            [BadLengthSample(name="E1_exon3", sequence_length=200)],
            [SampleWithInvalidBases(name="E2_exon2")],
            [
                Interpretation(
                    index=0,
                    name="E4",
                    exon2="A" * 270,
                    exon3="G" * 276,
                )
            ],
            False,
            "",
            id="batch_mode_doesnt_check",
        ),
        pytest.param(
            "single_sequence",
            "B",
            [],
            [],
            [],
            [],
            [
                Interpretation(
                    index=0,
                    name="E4",
                    exon2="A" * 270,
                    exon3="G" * 276,
                )
            ],
            False,
            "",
            id="single_sequence_mode_with_interpretation",
        ),
        pytest.param(
            "single_sequence",
            "C",
            [],
            [],
            [],
            [],
            [],
            False,
            "",
            id="single_sequence_mode_without_interpretation",
        ),
        pytest.param(
            "batch",
            "A",
            [],
            [],
            [],
            [],
            [],
            True,
            "foo bar baz",
            id="batch_mode_failed_no_other_issues",
        ),
        pytest.param(
            "batch",
            "B",
            [UnmatchedExon2(name="E1_exon2")],
            [UnmatchedExon3(name="E2_exon3"), UnmatchedExon3(name="E3_exon3")],
            [BadLengthSample(name="E1_exon3", sequence_length=200)],
            [SampleWithInvalidBases(name="E2_exon2")],
            [
                Interpretation(
                    index=0,
                    name="E4",
                    exon2="A" * 270,
                    exon3="G" * 276,
                )
            ],
            True,
            "foo bar baz",
            id="batch_mode_failed_with_other_redundant_issues",
        ),
        pytest.param(
            "single_sequence",
            "A",
            [],
            [],
            [],
            [],
            [],
            True,
            "foo bar baz",
            id="single_sequence_mode_failed_properly",
        ),
    ],
)
def test_run_clean_good_cases(
    db,
    session,
    hla_allele_list,
    mode: Literal["batch", "single_sequence"],
    locus: HLA_LOCUS,
    unmatched_exon2s: list[UnmatchedExon2],
    unmatched_exon3s: list[UnmatchedExon3],
    bad_length_samples: list[BadLengthSample],
    samples_with_invalid_bases: list[SampleWithInvalidBases],
    interpretations: list[Interpretation],
    failed: bool,
    failure_reason: str,
):
    run: Run = Run(
        session=session,
        mode=mode,
        locus=locus,
        hla_allele_list=hla_allele_list,
        failed=failed,
        failure_reason=failure_reason,
    )
    run.save()
    for unmatched_exon2 in unmatched_exon2s:
        unmatched_exon2.run = run
        unmatched_exon2.save()
    for unmatched_exon3 in unmatched_exon3s:
        unmatched_exon3.run = run
        unmatched_exon3.save()
    for bad_length_sample in bad_length_samples:
        bad_length_sample.run = run
        bad_length_sample.save()
    for sample_with_invalid_bases in samples_with_invalid_bases:
        sample_with_invalid_bases.run = run
        sample_with_invalid_bases.save()
    for interpretation in interpretations:
        interpretation.run = run
        interpretation.save()
    run.full_clean()


@pytest.mark.parametrize(
    (
        "locus, unmatched_exon2s, unmatched_exon3s, bad_length_samples, "
        "samples_with_invalid_bases, interpretations, failed, failure_reason, "
        "expected_error_codes"
    ),
    [
        pytest.param(
            "A",
            [UnmatchedExon2(name="E1_exon2")],
            [],
            [],
            [],
            [],
            False,
            "",
            {"erroneous_samples"},
            id="unmatched_exon2",
        ),
        pytest.param(
            "B",
            [],
            [UnmatchedExon3(name="E1_exon3"), UnmatchedExon3(name="E2_exon3")],
            [],
            [],
            [],
            False,
            "",
            {"erroneous_samples"},
            id="unmatched_exon3",
        ),
        pytest.param(
            "C",
            [],
            [],
            [BadLengthSample(name="E3", sequence_length=200)],
            [],
            [],
            False,
            "",
            {"erroneous_samples"},
            id="bad_length_sample",
        ),
        pytest.param(
            "A",
            [],
            [],
            [],
            [SampleWithInvalidBases(name="E4")],
            [],
            False,
            "",
            {"erroneous_samples"},
            id="sample_with_invalid_bases",
        ),
        pytest.param(
            "B",
            [],
            [],
            [],
            [],
            [
                Interpretation(
                    index=0,
                    name="E4",
                    exon2="A" * 270,
                    exon3="G" * 276,
                ),
                Interpretation(
                    index=1,
                    name="E5",
                    exon2="A" * 270,
                    exon3="C" * 276,
                ),
            ],
            False,
            "",
            {"multiple_interpretations"},
            id="multiple_interpretations",
        ),
        pytest.param(
            "C",
            [],
            [],
            [],
            [],
            [],
            True,
            "",
            {"failed_without_reason"},
            id="failed_without_reason",
        ),
        pytest.param(
            "C",
            [UnmatchedExon2(name="E1_exon2")],
            [UnmatchedExon3(name="E2_exon3"), UnmatchedExon3(name="E3_exon3")],
            [BadLengthSample(name="E1_exon3", sequence_length=200)],
            [SampleWithInvalidBases(name="E2_exon2")],
            [
                Interpretation(
                    index=0,
                    name="E4",
                    exon2="A" * 270,
                    exon3="G" * 276,
                ),
                Interpretation(
                    index=1,
                    name="E5",
                    exon2="A" * 270,
                    exon3="C" * 276,
                ),
            ],
            True,
            "",
            {"erroneous_samples", "multiple_interpretations", "failed_without_reason"},
            id="erroneous_samples_and_multiple_interpretations_and_failed_without_reason",
        ),
    ],
)
def test_run_clean_bad_cases(
    db,
    session,
    hla_allele_list,
    locus: HLA_LOCUS,
    unmatched_exon2s: list[UnmatchedExon2],
    unmatched_exon3s: list[UnmatchedExon3],
    bad_length_samples: list[BadLengthSample],
    samples_with_invalid_bases: list[SampleWithInvalidBases],
    interpretations: list[Interpretation],
    failed: bool,
    failure_reason: str,
    expected_error_codes: set[str],
):
    run: Run = Run(
        session=session,
        mode="single_sequence",
        locus=locus,
        hla_allele_list=hla_allele_list,
        failed=failed,
        failure_reason=failure_reason,
    )
    run.save()
    for unmatched_exon2 in unmatched_exon2s:
        unmatched_exon2.run = run
        unmatched_exon2.save()
    for unmatched_exon3 in unmatched_exon3s:
        unmatched_exon3.run = run
        unmatched_exon3.save()
    for bad_length_sample in bad_length_samples:
        bad_length_sample.run = run
        bad_length_sample.save()
    for sample_with_invalid_bases in samples_with_invalid_bases:
        sample_with_invalid_bases.run = run
        sample_with_invalid_bases.save()
    for interpretation in interpretations:
        interpretation.run = run
        interpretation.save()
    with pytest.raises(ValidationError) as excinfo:
        run.full_clean()
        assert {
            e.code
            for e in getattr(excinfo, "messages", [])  # makes mypy happy
        } == expected_error_codes


@pytest.mark.parametrize(
    "statuses, expected_result",
    [
        pytest.param(["PENDING"], False, id="single_interp_pending"),
        pytest.param(["RUNNING"], False, id="single_interp_running"),
        pytest.param(["COMPLETE"], True, id="single_interp_complete"),
        pytest.param(["FAILED"], True, id="single_interp_failed"),
        pytest.param(
            ["NO_MATCHING_STANDARDS"], True, id="single_interp_no_matching_standards"
        ),
        pytest.param(["STOPPED"], True, id="single_interp_stopped"),
        pytest.param(["COMPLETE", "COMPLETE"], True, id="multiple_complete"),
        pytest.param(["PENDING", "RUNNING"], False, id="multiple_not_done"),
        pytest.param(["RUNNING", "FAILED"], False, id="first_not_done"),
        pytest.param(["FAILED", "RUNNING"], False, id="last_not_done"),
        pytest.param(
            [
                "COMPLETE",
                "FAILED",
                "COMPLETE",
                "NO_MATCHING_STANDARDS",
                "RUNNING",
                "PENDING",
            ],
            False,
            id="typical_case_not_done",
        ),
        pytest.param(
            [
                "COMPLETE",
                "COMPLETE",
                "NO_MATCHING_STANDARDS",
                "COMPLETE",
                "FAILED",
                "COMPLETE",
                "COMPLETE",
            ],
            True,
            id="typical_case_done",
        ),
    ],
)
def test_run_is_complete_not_failed(
    db,
    session,
    hla_allele_list,
    statuses: list[INTERPRETATION_STATUS],
    expected_result: bool,
):
    run: Run = Run(
        session=session,
        mode="batch",
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()

    finished = (
        "COMPLETE",
        "FAILED",
        "NO_MATCHING_STANDARDS",
        "STOPPED",
    )
    tz = ZoneInfo("America/Vancouver")
    for idx, status in enumerate(statuses):
        start_time: datetime | None = None
        end_time: datetime | None = None

        if status in finished:
            start_time = datetime(2026, 8, 27, 12, idx, 0, tzinfo=tz)
            end_time = datetime(2026, 8, 27, 12, idx, 30, tzinfo=tz)

        run.interpretations.create(
            start_time=start_time,
            end_time=end_time,
            index=idx,
            name=f"Interpretation {idx}",
            status=status,
            exon2="A" * 270,
            exon3="A" * 276,
        )

    assert run.is_complete() == expected_result


def test_run_is_complete_failed(
    db,
    session,
    hla_allele_list,
):
    run: Run = Run(
        session=session,
        mode="batch",
        locus="B",
        hla_allele_list=hla_allele_list,
        failed=True,
        failure_reason="foo bar baz",
    )
    assert run.is_complete()


@pytest.mark.parametrize(
    "exon2, intron, exon3, locus, expected_exon2, expected_intron, expected_exon3",
    [
        pytest.param(
            "A" * 270,
            "",
            "G" * 276,
            "B",
            (1,) * 270,
            (),
            (4,) * 276,
            id="b_no_intron",
        ),
        pytest.param(
            "A" * 270,
            "T" * 100,
            "G" * 276,
            "C",
            (1,) * 270,
            (8,) * 100,
            (4,) * 276,
            id="c_with_intron",
        ),
    ],
)
def test_interpretation_get_hla_sequence(
    db,
    session,
    hla_allele_list,
    exon2: str,
    intron: str,
    exon3: str,
    locus: HLA_LOCUS,
    expected_exon2: tuple[int, ...],
    expected_intron: tuple[int, ...],
    expected_exon3: tuple[int, ...],
):
    run: Run = Run(
        session=session,
        mode="single sequence",
        locus=locus,
        hla_allele_list=hla_allele_list,
    )
    run.save()
    interp: Interpretation = run.interpretations.create(
        index=1,
        name="Dummy interpretation",
        exon2=exon2,
        intron=intron,
        exon3=exon3,
    )
    expected_result: HLASequence = HLASequence(
        two=expected_exon2,
        intron=expected_intron,
        three=expected_exon3,
        name="Dummy interpretation",
        locus=locus,
    )
    assert interp.get_hla_sequence() == expected_result


@pytest.fixture
def hla_sequence() -> HLASequence:
    return HLASequence(
        name="Dummy interpretation",
        locus="B",
        two=(1,) * 270,
        intron=(),
        three=(4,) * 276,
    )


@pytest.fixture
def b_allele_frequencies() -> dict[HLAProteinPair, int]:
    return HLAAlgorithm.load_default_hla_frequencies()["B"]


def test_interpretation_as_hla_interpretation(
    interp: Interpretation,
    hla_sequence: HLASequence,
    b_allele_frequencies: dict[HLAProteinPair, int],
):
    # Create a few matches that all have one mismatch.
    interp.matching_allele_pairs.create(
        allele_1="B*15:01:01",
        allele_2="B*17:02:02",
        sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
    )
    interp.matching_allele_pairs.create(
        allele_1="B*01:01:01",
        allele_2="B*02:02:02",
        sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
    )  # identical to the first one
    interp.matching_allele_pairs.create(
        allele_1="B*15:15:15",
        allele_2="B*100:01:01",
        sequence="A" * 199 + "C" + "A" * 70 + "G" * 276,
    )
    interp.matching_allele_pairs.create(
        allele_1="B*50:50:50",
        allele_2="B*51:51:51",
        sequence="A" * 270 + "G" * 99 + "C" + "G" * 176,
    )

    expected_result = HLAInterpretation(
        hla_sequence=hla_sequence,
        matches={
            HLACombinedStandard(
                standard_bin=(1,) * 99 + (5,) + (1,) * 170 + (4,) * 276,
                possible_allele_pairs=(
                    ("B*01:01:01", "B*02:02:02"),
                    ("B*15:01:01", "B*17:02:02"),
                ),
            ): HLAMatchDetails(
                mismatches=[
                    HLAMismatch(index=100, sequence_base="A", standard_base="R")
                ]
            ),
            HLACombinedStandard(
                standard_bin=(1,) * 199 + (2,) + (1,) * 70 + (4,) * 276,
                possible_allele_pairs=(("B*15:15:15", "B*100:01:01"),),
            ): HLAMatchDetails(
                mismatches=[
                    HLAMismatch(index=200, sequence_base="A", standard_base="C")
                ]
            ),
            HLACombinedStandard(
                standard_bin=(1,) * 270 + (4,) * 99 + (2,) + (4,) * 176,
                possible_allele_pairs=(("B*50:50:50", "B*51:51:51"),),
            ): HLAMatchDetails(
                mismatches=[
                    HLAMismatch(index=370, sequence_base="G", standard_base="C")
                ]
            ),
        },
        allele_frequencies=b_allele_frequencies,
    )

    assert interp.as_hla_interpretation == expected_result


@pytest.mark.parametrize(
    "status, error_msg",
    [
        pytest.param(
            Interpretation.PENDING,
            "Analysis has not completed",
            id="pending",
        ),
        pytest.param(
            Interpretation.RUNNING,
            "Analysis has not completed",
            id="running",
        ),
        pytest.param(
            Interpretation.FAILED,
            "Analysis did not complete successfully",
            id="failed",
        ),
        pytest.param(
            Interpretation.NO_MATCHING_STANDARDS,
            "Analysis did not complete successfully",
            id="no_matching_standards",
        ),
        pytest.param(
            Interpretation.STOPPED,
            "Analysis did not complete successfully",
            id="stopped",
        ),
    ],
)
def test_interpretation_as_hla_interpretation_not_complete(
    interp: Interpretation,
    status: INTERPRETATION_STATUS,
    error_msg: str,
):
    interp.status = status
    with pytest.raises(RuntimeError, match=error_msg):
        interp.as_hla_interpretation


def test_interpretation_as_hla_interpretation_run_before_and_after_complete(
    interp: Interpretation,
    hla_sequence: HLASequence,
    b_allele_frequencies: dict[HLAProteinPair, int],
):
    interp.status = Interpretation.PENDING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.as_hla_interpretation

    interp.status = Interpretation.RUNNING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.as_hla_interpretation

    interp.matching_allele_pairs.create(
        allele_1="B*100:01:01",
        allele_2="B*200:01:01",
        sequence="A" * 270 + "G" * 276,
    )
    interp.status = Interpretation.COMPLETE

    expected_result = HLAInterpretation(
        hla_sequence=hla_sequence,
        matches={
            HLACombinedStandard(
                standard_bin=(1,) * 270 + (4,) * 276,
                possible_allele_pairs=(("B*100:01:01", "B*200:01:01"),),
            ): HLAMatchDetails(mismatches=[]),
        },
        allele_frequencies=b_allele_frequencies,
    )
    assert interp.as_hla_interpretation == expected_result


@pytest.mark.parametrize(
    "badly_ended_status",
    [
        pytest.param(Interpretation.FAILED, id="failed"),
        pytest.param(Interpretation.NO_MATCHING_STANDARDS, id="no_matching_standards"),
        pytest.param(Interpretation.STOPPED, id="stopped"),
    ],
)
def test_interpretation_as_hla_interpretation_run_before_and_after_badly_ended(
    interp: Interpretation,
    badly_ended_status: INTERPRETATION_STATUS,
):
    interp.status = Interpretation.PENDING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.as_hla_interpretation

    interp.status = Interpretation.RUNNING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.as_hla_interpretation

    interp.status = badly_ended_status
    with pytest.raises(RuntimeError, match="Analysis did not complete successfully"):
        interp.as_hla_interpretation


# Similar tests for best_matching_allele_pairs.
def test_interpretation_best_matching_allele_pairs(
    interp: Interpretation,
):
    # Create a few matches that all have one mismatch.
    interp.matching_allele_pairs.create(
        allele_1="B*15:01:01",
        allele_2="B*17:02:02",
        sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
    )
    interp.matching_allele_pairs.create(
        allele_1="B*01:01:01",
        allele_2="B*02:02:02",
        sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
    )  # identical to the first one
    interp.matching_allele_pairs.create(
        allele_1="B*15:15:15",
        allele_2="B*100:01:01",
        sequence="A" * 199 + "C" + "A" * 70 + "G" * 276,
    )
    interp.matching_allele_pairs.create(
        allele_1="B*50:50:50",
        allele_2="B*51:51:51",
        sequence="A" * 270 + "G" * 99 + "C" + "G" * 176,
    )

    expected_result = AllelePairs(
        allele_pairs=[
            ("B*01:01:01", "B*02:02:02"),
            ("B*15:01:01", "B*17:02:02"),
            ("B*15:15:15", "B*100:01:01"),
            ("B*50:50:50", "B*51:51:51"),
        ]
    )

    assert interp.best_matching_allele_pairs == expected_result


@pytest.mark.parametrize(
    "status, error_msg",
    [
        pytest.param(
            Interpretation.PENDING,
            "Analysis has not completed",
            id="pending",
        ),
        pytest.param(
            Interpretation.RUNNING,
            "Analysis has not completed",
            id="running",
        ),
        pytest.param(
            Interpretation.FAILED,
            "Analysis did not complete successfully",
            id="failed",
        ),
        pytest.param(
            Interpretation.NO_MATCHING_STANDARDS,
            "Analysis did not complete successfully",
            id="no_matching_standards",
        ),
        pytest.param(
            Interpretation.STOPPED,
            "Analysis did not complete successfully",
            id="stopped",
        ),
    ],
)
def test_interpretation_best_matching_allele_pairs_not_complete(
    interp: Interpretation,
    status: INTERPRETATION_STATUS,
    error_msg: str,
):
    interp.status = status
    with pytest.raises(RuntimeError, match=error_msg):
        interp.best_matching_allele_pairs


def test_interpretation_best_matching_allele_pairs_run_before_and_after_complete(
    interp: Interpretation,
):
    interp.status = Interpretation.PENDING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.as_hla_interpretation

    interp.status = Interpretation.RUNNING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.as_hla_interpretation

    interp.matching_allele_pairs.create(
        allele_1="B*100:01:01",
        allele_2="B*200:01:01",
        sequence="A" * 270 + "G" * 276,
    )
    interp.status = Interpretation.COMPLETE

    expected_result = AllelePairs(allele_pairs=[("B*100:01:01", "B*200:01:01")])
    assert interp.best_matching_allele_pairs == expected_result


@pytest.mark.parametrize(
    "badly_ended_status",
    [
        pytest.param(Interpretation.FAILED, id="failed"),
        pytest.param(Interpretation.NO_MATCHING_STANDARDS, id="no_matching_standards"),
        pytest.param(Interpretation.STOPPED, id="stopped"),
    ],
)
def test_interpretation_best_matching_allele_pairs_run_before_and_after_badly_ended(
    interp: Interpretation,
    badly_ended_status: INTERPRETATION_STATUS,
):
    interp.status = Interpretation.PENDING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.best_matching_allele_pairs

    interp.status = Interpretation.RUNNING
    with pytest.raises(RuntimeError, match="Analysis has not completed"):
        interp.best_matching_allele_pairs

    interp.status = badly_ended_status
    with pytest.raises(RuntimeError, match="Analysis did not complete successfully"):
        interp.best_matching_allele_pairs


@pytest.mark.parametrize(
    "sequence, expected_result_context",
    [
        pytest.param(
            "A" * 99 + "C" + "A" * 99 + "R" + "A" * 70 + "G" * 99 + "T" + "G" * 176,
            nullcontext(
                [
                    HLAMismatch(index=100, sequence_base="A", standard_base="C"),
                    HLAMismatch(index=200, sequence_base="A", standard_base="R"),
                    HLAMismatch(index=370, sequence_base="G", standard_base="T"),
                ]
            ),
            id="good_case",
        ),
        pytest.param(
            "",
            pytest.raises(ValueError, match="standard must be non-trivial"),
            id="zero_length_sequence",
        ),
        pytest.param(
            "A" * 270 + "T" * 10 + "G" * 276,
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

    with expected_result_context as e:
        assert matching_allele_pair.mismatches() == e


def test_db_matching_allele_pair_as_matching_allele_pair(interp: Interpretation):
    sequence: str = (
        "A" * 99 + "C" + "A" * 99 + "R" + "A" * 70 + "G" * 99 + "T" + "G" * 176
    )
    matching_allele_pair: DbMatchingAllelePair = interp.matching_allele_pairs.create(
        allele_1="B*01:01:01", allele_2="B*02:02:02", sequence=sequence
    )

    expected_result = MatchingAllelePair(
        standard_bin=(
            (1,) * 99
            + (2,)
            + (1,) * 99
            + (5,)
            + (1,) * 70
            + (4,) * 99
            + (8,)
            + (4,) * 176
        ),
        mismatch_count=3,
        allele_1="B*01:01:01",
        allele_2="B*02:02:02",
    )
    assert matching_allele_pair.as_matching_allele_pair == expected_result


def test_db_matching_allele_pair_as_matching_allele_pair_mismatches_exception(
    interp: Interpretation,
):
    matching_allele_pair: DbMatchingAllelePair = interp.matching_allele_pairs.create(
        allele_1="B*01:01:01", allele_2="B*02:02:02", sequence=""
    )
    with pytest.raises(ValueError, match="standard must be non-trivial"):
        matching_allele_pair.as_matching_allele_pair
