import pytest
from channels.layers import get_channel_layer
from channels.testing import ApplicationCommunicator
from django.contrib.sessions.models import Session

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
