from datetime import datetime
from importlib import import_module
from zoneinfo import ZoneInfo

import pytest
from django.conf import settings
from django.contrib.sessions.middleware import SessionMiddleware
from django.contrib.sessions.models import Session
from rest_framework.reverse import reverse
from rest_framework.test import APIRequestFactory

from .models import Interpretation, Run
from .views import RunViewSet

SessionStore = import_module(settings.SESSION_ENGINE).SessionStore


def test_run_viewset_get_csv_single_sequence(db, hla_allele_list):
    # Create a SessionStore (and the Session that goes with it).
    session_store = SessionStore()
    session_store.create()
    session: Session = Session.objects.get(session_store.session_key)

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
    interp.matching_allele_pairs.create(
        allele_1="B*15:01:01",
        allele_2="B*22:01:22",
        sequence="A" * 99 + "R" + "A" * 170 + "G" * 276,
    )

    # Build a dummy request to the view and attach the SessionStore associated
    # with the session:
    request = APIRequestFactory().get(reverse("run-get-csv", kwargs={"pk": session.pk}))
    request.session = session_store
    get_csv_view = RunViewSet.as_view(
        actions={"get": "retrieve"},
    )
    response = get_csv_view(request, pk=session.pk)

    exon2_seq = "A" * 99 + "R" + "A" * 170
    exon3_seq = "G" * 276
    output_csv = f"""
enum,alleles_clean,alleles,ambiguous,homozygous,mismatch_count,mismatches,exon2,intron,exon3
Dummy interpretation,B*15:01:01 - B*22:01:22,B*15:01:01 - B*22:01:22,0,0,1,100:A->R,{exon2_seq},,{exon3_seq}
"""

    assert response.data == {
        "completed": True,
        "output_csv": output_csv,
    }
