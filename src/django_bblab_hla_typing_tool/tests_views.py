from datetime import datetime
from importlib import import_module
from pathlib import Path
from typing import TypedDict
from zoneinfo import ZoneInfo

import pytest
from django.conf import settings
from django.contrib.sessions.models import Session
from django.core.files.base import ContentFile
from django.test import Client
from rest_framework.response import Response
from rest_framework.reverse import reverse
from rest_framework.status import HTTP_404_NOT_FOUND
from rest_framework.test import APIRequestFactory

from .models import DbMatchingAllelePair, HLAAlleleList, Interpretation, Run
from .views import RunViewSet

SessionStore = import_module(settings.SESSION_ENGINE).SessionStore


class InterpForTesting(TypedDict):
    interp: Interpretation
    matching_allele_pairs: list[DbMatchingAllelePair]


tz = ZoneInfo("America/Vancouver")


@pytest.mark.parametrize(
    "interps_for_testing, expected_csv_rows",
    [
        pytest.param(
            [
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
                        index=1,
                        name="Dummy interpretation",
                        status=Interpretation.COMPLETE,
                        exon2="A" * 270,
                        intron="",
                        exon3="G" * 276,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*15:01:01",
                            allele_2="B*22:01:22",
                            sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                        ),
                    ],
                },
            ],
            [
                (
                    "Dummy interpretation,B*15:01:01 - B*22:01:22,"
                    "B*15:01:01 - B*22:01:22,0,0,1,100:A->R,"
                    f"{'A' * 270},,{'G' * 276}"
                ),
            ],
            id="single_sequence_one_match",
        ),
        pytest.param(
            [
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
                        index=1,
                        name="Dummy interpretation",
                        status=Interpretation.COMPLETE,
                        exon2="A" * 270,
                        intron="",
                        exon3="G" * 276,
                    ),
                    "matching_allele_pairs": [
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
                }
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
            id="typical_single_sequence_case",
        ),
        pytest.param(
            [
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
                        index=1,
                        name="E1",
                        status=Interpretation.COMPLETE,
                        exon2="A" * 270,
                        intron="",
                        exon3="G" * 276,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*15:01:01",
                            allele_2="B*22:01:22",
                            sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                        ),
                    ],
                },
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 13, 1, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 14, 0, 0, tzinfo=tz),
                        index=2,
                        name="E2",
                        status=Interpretation.COMPLETE,
                        exon2="AT" * 135,
                        intron="",
                        exon3="CG" * 138,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*100:01:01",
                            allele_2="B*100:01:01",
                            sequence="AT" * 50 + "CC" + "AT" * 84 + "CG" * 138,
                        ),
                    ],
                },
            ],
            [
                (
                    "E1,B*15:01:01 - B*22:01:22,"
                    "B*15:01:01 - B*22:01:22,0,0,1,100:A->R,"
                    f"{'A' * 270},,{'G' * 276}"
                ),
                (
                    "E2,B*100:01:01 - B*100:01:01,"
                    "B*100:01:01 - B*100:01:01,0,1,2,101:A->C;102:T->C,"
                    f"{'AT' * 135},,{'CG' * 138}"
                ),
            ],
            id="batch_sequence_ordered_one_match_each",
        ),
        pytest.param(
            [
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 13, 1, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 14, 0, 0, tzinfo=tz),
                        index=2,
                        name="E2",
                        status=Interpretation.COMPLETE,
                        exon2="AT" * 135,
                        intron="",
                        exon3="CG" * 138,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*100:01:01",
                            allele_2="B*100:01:01",
                            sequence="AT" * 50 + "CC" + "AT" * 84 + "CG" * 138,
                        ),
                    ],
                },
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
                        index=1,
                        name="E1",
                        status=Interpretation.COMPLETE,
                        exon2="A" * 270,
                        intron="",
                        exon3="G" * 276,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*15:01:01",
                            allele_2="B*22:01:22",
                            sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                        ),
                    ],
                },
            ],
            [
                (
                    "E1,B*15:01:01 - B*22:01:22,"
                    "B*15:01:01 - B*22:01:22,0,0,1,100:A->R,"
                    f"{'A' * 270},,{'G' * 276}"
                ),
                (
                    "E2,B*100:01:01 - B*100:01:01,"
                    "B*100:01:01 - B*100:01:01,0,1,2,101:A->C;102:T->C,"
                    f"{'AT' * 135},,{'CG' * 138}"
                ),
            ],
            id="batch_sequence_out_of_order_one_match_each",
        ),
        pytest.param(
            [
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 13, 1, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 14, 0, 0, tzinfo=tz),
                        index=2,
                        name="E2",
                        status=Interpretation.COMPLETE,
                        exon2="AT" * 135,
                        intron="",
                        exon3="CG" * 138,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*100:01:01",
                            allele_2="B*100:01:01",
                            sequence="AT" * 50 + "CC" + "AT" * 84 + "CG" * 138,
                        ),
                    ],
                },
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
                        index=1,
                        name="E1",
                        status=Interpretation.COMPLETE,
                        exon2="A" * 270,
                        intron="",
                        exon3="G" * 276,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*15:01:01",
                            allele_2="B*22:01:22",
                            sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
                        ),
                    ],
                },
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 14, 1, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 15, 0, 0, tzinfo=tz),
                        index=3,
                        name="E3",
                        status=Interpretation.COMPLETE,
                        exon2="R" * 270,
                        intron="",
                        exon3="Y" * 276,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*150:01:01",
                            allele_2="B*151:01:01",
                            sequence="R" * 270 + "Y" * 276,
                        ),
                        DbMatchingAllelePair(
                            allele_1="B*150:01:01",
                            allele_2="B*151:02",
                            sequence="R" * 270 + "Y" * 276,
                        ),
                    ],
                },
                {
                    "interp": Interpretation(
                        start_time=datetime(2026, 8, 28, 14, 1, 0, tzinfo=tz),
                        end_time=datetime(2026, 8, 28, 15, 0, 0, tzinfo=tz),
                        index=4,
                        name="E4",
                        status=Interpretation.COMPLETE,
                        exon2="R" * 270,
                        intron="",
                        exon3="S" * 276,
                    ),
                    "matching_allele_pairs": [
                        DbMatchingAllelePair(
                            allele_1="B*150:01:01",
                            allele_2="B*151:01:01",
                            sequence="R" * 270 + "S" * 100 + "C" + "S" * 175,
                        ),
                        DbMatchingAllelePair(
                            allele_1="B*152:01:01",
                            allele_2="B*153:02",
                            sequence="R" * 270 + "S" * 100 + "G" + "S" * 175,
                        ),
                    ],
                },
            ],
            [
                (
                    "E1,B*15:01:01 - B*22:01:22,"
                    "B*15:01:01 - B*22:01:22,0,0,1,100:A->R,"
                    f"{'A' * 270},,{'G' * 276}"
                ),
                (
                    "E2,B*100:01:01 - B*100:01:01,"
                    "B*100:01:01 - B*100:01:01,0,1,2,101:A->C;102:T->C,"
                    f"{'AT' * 135},,{'CG' * 138}"
                ),
                (
                    "E3,B*150:01:01 - B*151,"
                    "B*150:01:01 - B*151:01:01;B*150:01:01 - B*151:02,"
                    "0,0,0,,"
                    f"{'R' * 270},,{'Y' * 276}"
                ),
                (
                    "E4,B*150:01:01 - B*151:01:01,"
                    "B*150:01:01 - B*151:01:01;B*152:01:01 - B*153:02,"
                    "1,0,1,371:S->C/G,"
                    f"{'R' * 270},,{'S' * 276}"
                ),
            ],
            id="typical_case",
        ),
    ],
)
def test_run_viewset_get_csv(
    db,
    hla_allele_list: HLAAlleleList,
    interps_for_testing: list[InterpForTesting],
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

    # If there's only one interpretation, test in both batch and single sequence
    # mode.  Otherwise, just test in batch mode.
    modes_to_test: list[str] = ["batch"]
    if len(interps_for_testing) == 1:
        modes_to_test = ["single_sequence", "batch"]

    for interp_for_testing in interps_for_testing:
        interp = interp_for_testing["interp"]
        interp.run = run
        interp.save()

        for matching_allele_pair in interp_for_testing["matching_allele_pairs"]:
            matching_allele_pair.interpretation = interp
            matching_allele_pair.save()

    # Build a dummy request to the view and attach the SessionStore associated
    # with the session:
    request = APIRequestFactory().get(reverse("run-get-csv", kwargs={"pk": run.pk}))
    request.session = session_store
    get_csv_view = RunViewSet.as_view(
        actions={"get": "get_csv"},
    )

    csv_header = (
        "enum,alleles_clean,alleles,ambiguous,homozygous,mismatch_count,"
        "mismatches,exon2,intron,exon3"
    )

    for mode in modes_to_test:
        run.mode = mode
        run.save()
        response = get_csv_view(request, pk=run.pk)
        assert response.data == {
            "completed": True,
            "output_csv": "\r\n".join([csv_header] + expected_csv_rows) + "\r\n",
        }


def test_run_viewset_get_csv_not_complete(
    db,
    hla_allele_list: HLAAlleleList,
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

    run.interpretations.create(
        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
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


def test_get_queryset_hides_runs_with_different_sessions(
    db, hla_allele_list: HLAAlleleList
):
    # Create two Sessions.
    run_session_store = SessionStore()
    run_session_store.create()
    run_session: Session = Session.objects.get(pk=run_session_store.session_key)

    other_session_store = SessionStore()
    other_session_store.create()

    run: Run = Run(
        session=run_session,
        mode="single sequence",
        locus="C",
        hla_allele_list=hla_allele_list,
    )
    run.save()

    run.interpretations.create(
        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
        index=1,
        name="Dummy interpretation",
        status=Interpretation.RUNNING,
        exon2="A" * 270,
        intron="",
        exon3="G" * 276,
    )

    # Now try to access it from the other session.
    request = APIRequestFactory().get(reverse("run-get-csv", kwargs={"pk": run.pk}))
    request.session = other_session_store
    get_csv_view = RunViewSet.as_view(
        actions={"get": "get_csv"},
    )

    response = get_csv_view(request, pk=run.pk)
    assert response.status_code == HTTP_404_NOT_FOUND


def test_get_queryset_only_shows_associated_runs(db, hla_allele_list: HLAAlleleList):
    # Create two Sessions.
    run1_session_store = SessionStore()
    run1_session_store.create()
    run1_session: Session = Session.objects.get(pk=run1_session_store.session_key)

    run2_session_store = SessionStore()
    run2_session_store.create()
    run2_session: Session = Session.objects.get(pk=run2_session_store.session_key)

    run1: Run = Run(
        session=run1_session,
        mode="single sequence",
        locus="C",
        hla_allele_list=hla_allele_list,
    )
    run1.save()
    run1.interpretations.create(
        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
        index=1,
        name="Run 1 only sample",
        status=Interpretation.RUNNING,
        exon2="A" * 270,
        intron="",
        exon3="G" * 276,
    )

    run2: Run = Run(
        session=run2_session,
        mode="batch",
        locus="A",
        hla_allele_list=hla_allele_list,
    )
    run2.save()
    run2.interpretations.create(
        start_time=datetime(2026, 8, 28, 12, 30, 0, tzinfo=tz),
        index=1,
        name="Run 2 only sample",
        status=Interpretation.RUNNING,
        exon2="A" * 270,
        intron="",
        exon3="G" * 276,
    )

    get_csv_view = RunViewSet.as_view(actions={"get": "list"})

    # The first session should only see run 1:
    request = APIRequestFactory().get(reverse("run-list"))
    request.session = run1_session_store
    response = get_csv_view(request)
    assert len(response.data) == 1
    run_dict = response.data[0]
    assert run_dict["id"] == run1.pk

    # The second session should only see run 2:
    request = APIRequestFactory().get(reverse("run-list"))
    request.session = run2_session_store
    response = get_csv_view(request)
    assert len(response.data) == 1
    run_dict = response.data[0]
    assert run_dict["id"] == run2.pk


@pytest.mark.parametrize(
    "raw_hla_allele_lists",
    [
        pytest.param(
            [Path(__file__).parent / "testing" / "bblab_hla_standards.yaml"],
            id="one_allele_list",
        ),
        pytest.param(
            [
                Path(__file__).parent / "testing" / "bblab_hla_standards.yaml",
                Path(__file__).parent / "testing" / "hla_standards.yaml",
            ],
            id="two_allele_lists",
        ),
        pytest.param(
            [
                Path(__file__).parent / "testing" / "bblab_hla_standards.yaml",
                Path(__file__).parent / "testing" / "bblab_hla_standards.yaml",
                Path(__file__).parent / "testing" / "hla_standards.yaml",
                Path(__file__).parent / "testing" / "bblab_hla_standards.yaml",
                Path(__file__).parent / "testing" / "testing_hla_standards.yaml",
            ],
            id="typical_case",
        ),
    ],
)
@pytest.mark.parametrize("existing_session", [True, False])
def test_index(
    db,
    temp_media_root,
    raw_hla_allele_lists: list[Path],
    existing_session: bool,
    client: Client,
):
    # Create HLAAlleleList objects:
    allele_lists: list[HLAAlleleList] = []
    for idx, raw_allele_list_path in enumerate(raw_hla_allele_lists):
        hla_allele_list = HLAAlleleList(name=f"Allele list {idx}")
        # Trying to use the file itself caused a SuspiciousFileOperation, so:
        raw_allele_list_contents: str = raw_allele_list_path.read_text()

        hla_allele_list = HLAAlleleList(
            name=f"Allele list {idx}",
            standards_yaml=ContentFile(
                raw_allele_list_contents, name=f"hla_standards_{idx}.yaml"
            ),
        )
        hla_allele_list.save()
        allele_lists.append(hla_allele_list)

    if existing_session:
        # This instantiates and saves the session:
        client.session

    response: Response = client.get("/hla_typing/")
    assert len(response.templates) == 1
    response_template = response.templates[0]
    assert response_template.name == "django_bblab_hla_typing_tool/index.html"
    allele_lists = response.context["allele_lists"]
    assert response.context["allele_lists"] == allele_lists

    for allele_list in allele_lists:
        if allele_list.standards_yaml:
            allele_list.standards_yaml.delete()
