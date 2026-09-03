from datetime import datetime
from importlib import import_module
from zoneinfo import ZoneInfo

import pytest
from django.conf import settings
from django.contrib.sessions.models import Session
from rest_framework.reverse import reverse
from rest_framework.test import APIRequestFactory

from .models import DbMatchingAllelePair, Interpretation, Run
from .views import RunViewSet

SessionStore = import_module(settings.SESSION_ENGINE).SessionStore


@pytest.mark.parametrize(
    "matching_allele_pairs, expected_csv_rows",
    [
        pytest.param(
            [
                DbMatchingAllelePair(
                    allele_1="B*15:01:01",
                    allele_2="B*22:01:22",
                    sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                ),
            ],
            [
                (
                    "Dummy interpretation,B*15:01:01 - B*22:01:22,"
                    "B*15:01:01 - B*22:01:22,0,0,1,100:A->R,"
                    f"{'A' * 270},,{'G' * 276}"
                ),
            ],
            id="one_match",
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
                (
                    "Dummy interpretation,"
                    "B*15:01:01 - B*17:02:02,"
                    "B*15:01:01 - B*17:02:02;B*18:01:01 - B*19:02:02;B*20:01:01 - B*21:02:02,"
                    "1,0,3,"
                    "100:A->T;200:A->G/R;269:A->C;270:A->C;271:G->C;370:G->Y;470:G->T,"
                    f"{'A' * 270},,{'G' * 276}"
                ),
            ],
            id="typical_case",
        ),
    ],
)
def test_run_viewset_get_csv_single_sequence(
    db,
    hla_allele_list,
    matching_allele_pairs: list[DbMatchingAllelePair],
    expected_csv_rows: list[str],
):
    # Create a SessionStore (and the Session that goes with it).
    session_store = SessionStore()
    session_store.create()
    session: Session = Session.objects.get(pk=session_store.session_key)

    run: Run = Run(
        session=session,
        mode="single sequence",
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()

    tz = ZoneInfo("America/Vancouver")
    interp = run.interpretations.create(
        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
        index=1,
        name="Dummy interpretation",
        status=Interpretation.COMPLETE,
        exon2="A" * 270,
        intron="",
        exon3="G" * 276,
    )
    for matching_allele_pair in matching_allele_pairs:
        matching_allele_pair.interpretation = interp
        matching_allele_pair.save()

    # Build a dummy request to the view and attach the SessionStore associated
    # with the session:
    request = APIRequestFactory().get(reverse("run-get-csv", kwargs={"pk": run.pk}))
    request.session = session_store
    get_csv_view = RunViewSet.as_view(
        actions={"get": "get_csv"},
    )
    response = get_csv_view(request, pk=run.pk)

    csv_header = (
        "enum,alleles_clean,alleles,ambiguous,homozygous,mismatch_count,"
        "mismatches,exon2,intron,exon3"
    )

    assert response.data == {
        "completed": True,
        "output_csv": "\r\n".join([csv_header] + expected_csv_rows) + "\r\n",
    }


def test_run_viewset_get_csv_not_complete(
    db,
    hla_allele_list,
):
    # Create a SessionStore (and the Session that goes with it).
    session_store = SessionStore()
    session_store.create()
    session: Session = Session.objects.get(pk=session_store.session_key)

    run: Run = Run(
        session=session,
        mode="single sequence",
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()

    tz = ZoneInfo("America/Vancouver")
    run.interpretations.create(
        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
        index=1,
        name="Dummy interpretation",
        status=Interpretation.RUNNING,
        exon2="A" * 270,
        intron="",
        exon3="G" * 276,
    )

    # Build a dummy request to the view and attach the SessionStore associated
    # with the session:
    request = APIRequestFactory().get(reverse("run-get-csv", kwargs={"pk": run.pk}))
    request.session = session_store
    get_csv_view = RunViewSet.as_view(
        actions={"get": "get_csv"},
    )
    response = get_csv_view(request, pk=run.pk)

    assert response.data == {
        "completed": False,
        "output_csv": None,
    }
