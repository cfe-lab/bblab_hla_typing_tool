from datetime import datetime
from importlib import import_module
from pathlib import Path
from typing import Literal
from zoneinfo import ZoneInfo

import pytest
from django.conf import settings
from django.contrib.sessions.models import Session
from django.core.files.base import ContentFile
from hla_algorithm.models import HLASequence
from hla_algorithm.utils import HLA_LOCUS

from .models import HLAAlleleList, Interpretation, Run

# This is recommended in the Django docs, though SESSION_ENGINE may not be set
# (in which case, sessions are database-backed):
# https://docs.djangoproject.com/en/6.1/topics/http/sessions/#using-sessions-out-of-views
SessionStore = import_module(settings.SESSION_ENGINE).SessionStore


INTERPRETATION_STATUS = Literal[
    "PENDING",
    "RUNNING",
    "COMPLETE",
    "FAILED",
    "NO_MATCHING_STANDARDS",
    "STOPPED",
]


@pytest.fixture
def hla_allele_list(db) -> HLAAlleleList:
    hla_allele_list = HLAAlleleList(name="Standard BBLab allele list")
    # Trying to use the file itself caused a SuspiciousFileOperation, so:
    raw_allele_list: str = (
        Path(__file__).parent / "testing" / "bblab_hla_standards.yaml"
    ).read_text()

    hla_allele_list = HLAAlleleList(
        name="Standard BBLab allele list",
        standards_yaml=ContentFile(raw_allele_list, name="bblab_hla_standards.yaml"),
    )
    hla_allele_list.save()
    return hla_allele_list


@pytest.fixture
def session(db) -> Session:
    s = SessionStore()
    s.create()
    return Session.objects.get(pk=s.session_key)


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
def test_run_is_complete(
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
