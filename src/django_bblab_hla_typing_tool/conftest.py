from collections.abc import Generator
from datetime import datetime
from importlib import import_module
from pathlib import Path
from zoneinfo import ZoneInfo

import pytest
from django.conf import settings
from django.contrib.sessions.models import Session
from django.core.files.base import ContentFile

from .models import HLAAlleleList, Interpretation, Run

# This is recommended in the Django docs, though SESSION_ENGINE may not be set
# (in which case, sessions are database-backed):
# https://docs.djangoproject.com/en/6.1/topics/http/sessions/#using-sessions-out-of-views
SessionStore = import_module(settings.SESSION_ENGINE).SessionStore


@pytest.fixture
def temp_media_root(db, tmp_path: Path) -> None:
    # Write files to a temp path:
    settings.MEDIA_ROOT = str(tmp_path)


@pytest.fixture
def hla_allele_list(db, temp_media_root) -> Generator[HLAAlleleList, None, None]:
    # Trying to use the file itself caused a SuspiciousFileOperation, so:
    raw_allele_list: str = (
        Path(__file__).parent / "testing" / "testing_hla_standards.yaml"
    ).read_text()

    hla_allele_list = HLAAlleleList(
        name="Reduced allele list for testing",
        standards_yaml=ContentFile(raw_allele_list, name="testing_hla_standards.yaml"),
    )
    hla_allele_list.save()
    yield hla_allele_list

    # Now, clean the file since we're done with it.
    if hla_allele_list.standards_yaml:
        hla_allele_list.standards_yaml.delete()


@pytest.fixture
def session_store(db):
    s = SessionStore()
    s.create()
    return s


@pytest.fixture
def session(db, session_store) -> Session:
    return Session.objects.get(pk=session_store.session_key)


@pytest.fixture
def interp(db, session, hla_allele_list) -> Interpretation:
    run: Run = Run(
        session=session,
        mode=Run.SINGLE_SEQUENCE,
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()

    tz = ZoneInfo("America/Vancouver")
    return run.interpretations.create(
        start_time=datetime(2026, 8, 28, 12, 0, 0, tzinfo=tz),
        end_time=datetime(2026, 8, 28, 13, 0, 0, tzinfo=tz),
        index=1,
        name="Dummy interpretation",
        status=Interpretation.COMPLETE,
        exon2="A" * 270,
        intron="",
        exon3="G" * 276,
    )


@pytest.fixture
def single_sequence_run(db, session_store, hla_allele_list: HLAAlleleList) -> Run:
    session = Session.objects.get(pk=session_store.session_key)
    run = Run(
        session=session,
        mode=Run.SINGLE_SEQUENCE,
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()
    return run


@pytest.fixture
def batch_run(db, session_store, hla_allele_list: HLAAlleleList) -> Run:
    session = Session.objects.get(pk=session_store.session_key)
    run = Run(
        session=session,
        mode=Run.BATCH,
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()
    return run


@pytest.fixture
def ssr_interp(db, single_sequence_run: Run) -> Interpretation:
    interp: Interpretation = single_sequence_run.interpretations.create(
        index=1,
        name="Dummy interpretation",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    return interp
