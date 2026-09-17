from unittest.mock import MagicMock

import pytest
from channels.layers import get_channel_layer
from channels.testing import ApplicationCommunicator
from django.contrib.sessions.models import Session
from hla_algorithm.utils import nuc2bin

from .conftest import SessionStore
from .consumers import HLAToolWorkerConsumer
from .models import DbMatchingAllelePair, HLAAlleleList, Interpretation, Run

b57_01_01g_exon2 = (
    "GCTCCCACTCCATGAGGTATTTCTACACCGCCATGTCCCGGCCCGGCCGCGGGGAGCCCCGCTTCATCGCAGTG"
    "GGCTACGTGGACGACACCCAGTTCGTGAGGTTCGACAGCGACGCCGCGAGTCCGAGGATGGCGCCCCGGGCGCC"
    "ATGGATAGAGCAGGAGGGGCCGGAGTATTGGGACGGGGAGACACGGAACATGAAGGCCTCCGCGCAGACTTACC"
    "GAGAGAACCTGCGGATCGCGCTCCGCTACTACAACCAGAGCGAGGCCG"
)
b57_01_01g_exon3 = (
    "GGTCTCACATCATCCAGGTGATGTATGGCTGCGACGTGGGGCCGGACGGGCGCCTCCTCCGCGGGCATGACCAG"
    "TCCGCCTACGACGGCAAGGATTACATCGCCCTGAACGAGGACCTGAGCTCCTGGACCGCGGCGGACACGGCGGC"
    "TCAGATCACCCAGCGCAAGTGGGAGGCGGCCCGTGTGGCGGAGCAGCTGAGAGCCTACCTGGAGGGCCTGTGCG"
    "TGGAGTGGCTCCGCAGATACCTGGAGAACGGGAAGGAGACGCTGCAGCGCGCGG"
)


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_hla_tool_worker_consumer(db, hla_allele_list: HLAAlleleList):
    s = SessionStore()
    await s.acreate()
    session = await Session.objects.aget(pk=s.session_key)

    run = Run(
        session=session,
        mode="single sequence",
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    await run.asave()
    # Give the interpretation a real sequence to process:
    interp: Interpretation = await run.interpretations.acreate(
        index=1,
        name="Dummy interpretation",
        status=Interpretation.PENDING,
        exon2=b57_01_01g_exon2,
        exon3=b57_01_01g_exon3,
    )

    comm = ApplicationCommunicator(
        HLAToolWorkerConsumer.as_asgi(),
        {"session": s},
    )

    channel_layer = get_channel_layer()
    # We need a channel that will belong to the channel group that the worker
    # will broadcast its updates to.
    channel_name: str = "testing_channel"
    await channel_layer.group_add(f"hla_tool_{session.pk}", channel_name)

    await comm.send_input(
        {
            "type": "worker_process_run",
            "session_key": s.session_key,
            "run_id": run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Next, we expect (after some processing) that the interpretation completed:
    match_found_event = await channel_layer.receive(channel_name)
    assert match_found_event["type"] == "websocket_controller_progress_reported"
    assert match_found_event["description"] == "matching allele pair found"

    # And another because the interpretation is now complete.
    interp_done_event = await channel_layer.receive(channel_name)
    assert interp_done_event["type"] == "websocket_controller_progress_reported"
    assert interp_done_event["description"] == "interpretation finished"

    # Check that the interpretation is complete.
    await interp.arefresh_from_db()
    assert interp.status == Interpretation.COMPLETE
    assert await interp.matching_allele_pairs.acount() == 1
    match: DbMatchingAllelePair = await interp.matching_allele_pairs.afirst()
    assert match.allele_1 == "B*57:01:01G"
    assert match.allele_2 == "B*57:01:01G"
    assert match.sequence == b57_01_01g_exon2 + b57_01_01g_exon3


@pytest.fixture
def session_store(db):
    s = SessionStore()
    s.create()
    return s


@pytest.fixture
def run(db, session_store, hla_allele_list: HLAAlleleList) -> Run:
    session = Session.objects.get(pk=session_store.session_key)
    run = Run(
        session=session,
        mode="single sequence",
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()
    return run


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_hla_tool_worker_consumer_no_matching_standards(
    db,
    mocker,
    session_store,
    run: Run,
):
    interp: Interpretation = await run.interpretations.acreate(
        index=1,
        name="Dummy interpretation",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )

    # Our script is that we start the interpretation and find no matching
    # standards.
    mock_hla_algorithm_class = mocker.patch(
        "django_bblab_hla_typing_tool.consumers.HLAAlgorithm"
    )
    mock_hla_algorithm_instance = MagicMock()
    mock_hla_algorithm_class.return_value = mock_hla_algorithm_instance
    mock_hla_algorithm_instance.get_matching_standards.return_value = []

    comm = ApplicationCommunicator(
        HLAToolWorkerConsumer.as_asgi(),
        {"session": session_store},
    )

    channel_layer = get_channel_layer()
    # We need a channel that will belong to the channel group that the worker
    # will broadcast its updates to.
    channel_name: str = "testing_channel"
    await channel_layer.group_add(f"hla_tool_{run.session.pk}", channel_name)

    # Kick off the run:
    await comm.send_input(
        {
            "type": "worker_process_run",
            "session_key": session_store.session_key,
            "run_id": run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Next, we expect (after some processing) that no matching standards were
    # found:
    nms_event = await channel_layer.receive(channel_name)
    assert nms_event["type"] == "websocket_controller_progress_reported"
    assert nms_event["description"] == "no matching standards found"

    # The worker should then exit:
    await comm.wait()

    mock_hla_algorithm_instance.combine_standards_stepper.assert_not_called()
    await interp.arefresh_from_db()
    assert interp.status == Interpretation.NO_MATCHING_STANDARDS
    assert interp.end_time is not None


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_hla_tool_worker_consumer_interpretation_deleted_right_away(
    db,
    mocker,
    session_store,
    run: Run,
):
    await run.interpretations.acreate(
        index=1,
        name="Dummy interpretation",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )

    # Our script is that we start the interpretation and find no matching
    # standards.
    mock_hla_algorithm_class = mocker.patch(
        "django_bblab_hla_typing_tool.consumers.HLAAlgorithm"
    )
    mock_hla_algorithm_instance = MagicMock()
    mock_hla_algorithm_class.return_value = mock_hla_algorithm_instance
    mock_hla_algorithm_instance.get_matching_standards.return_value = [MagicMock()]

    # We define a fake "stepper" which will delete the run (and therefore also
    # the interpretation) before yielding a dummy value.
    def fake_stepper():
        print(f"FOOOOOOOO deleting run {run}")
        run.delete()
        yield MagicMock()

    mock_alg_stepper = MagicMock()
    mock_hla_algorithm_instance.combine_standards_stepper.return_value = (
        mock_alg_stepper
    )
    mock_alg_stepper.side_effect = fake_stepper

    comm = ApplicationCommunicator(
        HLAToolWorkerConsumer.as_asgi(),
        {"session": session_store},
    )

    channel_layer = get_channel_layer()
    # We need a channel that will belong to the channel group that the worker
    # will broadcast its updates to.
    channel_name: str = "testing_channel"
    await channel_layer.group_add(f"hla_tool_{run.session.pk}", channel_name)

    # Kick off the run:
    await comm.send_input(
        {
            "type": "worker_process_run",
            "session_key": session_store.session_key,
            "run_id": run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # After the first dummy match is found, it discovers that the interpretation
    # is gone:
    interp_dne_event = await channel_layer.receive(channel_name)
    assert interp_dne_event["type"] == "interpretation_does_not_exist"

    # The worker should then exit:
    await comm.wait()

    mock_hla_algorithm_instance.combine_standards_stepper.assert_called_once_with(
        mock_hla_algorithm_instance.get_matching_standards.return_value,
        (1,) * 270 + (4,) * 276,
        0,
    )
