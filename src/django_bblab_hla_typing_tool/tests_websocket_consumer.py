import textwrap
from collections.abc import Generator
from contextlib import asynccontextmanager, nullcontext
from datetime import UTC, datetime
from typing import Literal

import pytest
from asgiref.sync import async_to_sync
from channels.layers import get_channel_layer
from channels.testing import WebsocketCommunicator
from django.contrib.sessions.models import Session
from hla_algorithm.utils import HLA_LOCUS

from .consumers import JOB_INSTRUCTION_TYPE, HLAJobInstruction, HLAToolConsumer
from .models import HLAAlleleList, Interpretation, Run
from .tests_utils import HLA_STANDARDS


@pytest.mark.parametrize(
    (
        "instruction, hla_allele_list_key, locus, mismatch_tolerance, "
        "input_fasta, expected_result"
    ),
    [
        pytest.param(
            "cancel",
            None,
            None,
            None,
            None,
            nullcontext(),
            id="cancel_with_all_else_none",
        ),
        pytest.param(
            "cancel",
            1234,
            "A",
            5,
            ">E12345-DRT\nCCTC\n",
            nullcontext(),
            id="cancel_with_all_else_filled",
        ),
        pytest.param(
            "single_sequence",
            1234,
            "A",
            5,
            ">E12345-DRT\nCCTC\n",
            nullcontext(),
            id="single_sequence_all_filled",
        ),
        pytest.param(
            "single_sequence",
            None,
            "A",
            5,
            ">E12345-DRT\nCCTC\n",
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="single_sequence_hla_allele_list_none",
        ),
        pytest.param(
            "single_sequence",
            1234,
            None,
            5,
            ">E12345-DRT\nCCTC\n",
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="single_sequence_locus_none",
        ),
        pytest.param(
            "single_sequence",
            1234,
            "A",
            None,
            ">E12345-DRT\nCCTC\n",
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="single_sequence_mismatch_tolerance_none",
        ),
        pytest.param(
            "single_sequence",
            1234,
            "A",
            5,
            None,
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="single_sequence_input_fasta_none",
        ),
        pytest.param(
            "single_sequence",
            None,
            None,
            None,
            None,
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="single_sequence_all_none",
        ),
        pytest.param(
            "batch",
            1234,
            "C",
            5,
            ">E12345-DRT\nCCTC\n>E12346-DRT\nCCTG\n",
            nullcontext(),
            id="batch_all_filled",
        ),
        pytest.param(
            "batch",
            None,
            "C",
            5,
            ">E12345-DRT\nCCTC\n>E12346-DRT\nCCTG\n",
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="batch_hla_allele_list_none",
        ),
        pytest.param(
            "batch",
            1234,
            None,
            5,
            ">E12345-DRT\nCCTC\n>E12346-DRT\nCCTG\n",
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="batch_locus_none",
        ),
        pytest.param(
            "batch",
            1234,
            "C",
            None,
            ">E12345-DRT\nCCTC\n>E12346-DRT\nCCTG\n",
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="batch_mismatch_tolerance_none",
        ),
        pytest.param(
            "batch",
            1234,
            "C",
            5,
            None,
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="batch_input_fasta_none",
        ),
        pytest.param(
            "batch",
            None,
            None,
            None,
            None,
            pytest.raises(
                ValueError,
                match=(
                    "HLA allele list, locus, mismatch tolerance, and sequences "
                    "must all be specified"
                ),
            ),
            id="batch_all_none",
        ),
    ],
)
def test_hla_job_instruction_check_instructions_complete(
    instruction: JOB_INSTRUCTION_TYPE,
    hla_allele_list_key: int | None,
    locus: HLA_LOCUS | None,
    mismatch_tolerance: int | None,
    input_fasta: str | None,
    expected_result,
):
    with expected_result:
        HLAJobInstruction(
            instruction=instruction,
            hla_allele_list_key=hla_allele_list_key,
            locus=locus,
            mismatch_tolerance=mismatch_tolerance,
            input_fasta=input_fasta,
        )


@pytest.mark.parametrize(
    "session_pk, expected_name",
    [
        pytest.param("abc", "hla_tool_abc", id="basic_case_letters"),
        pytest.param("123", "hla_tool_123", id="basic_case_numerals"),
        pytest.param(
            "ww7vkld79kjlkdsf789", "hla_tool_ww7vkld79kjlkdsf789", id="typical_case"
        ),
    ],
)
def test_channel_group_name(session_pk: str, expected_name: str):
    # Make a dummy session (without saving):
    s = Session()
    s.pk = session_pk
    assert HLAToolConsumer.channel_group_name(s) == expected_name


@pytest.mark.django_db(transaction=True)
@pytest.mark.asyncio
async def test_hla_tool_consumer_disconnect(db, session_store):
    wsc = WebsocketCommunicator(HLAToolConsumer.as_asgi(), "ws/hla/")
    wsc.scope["session"] = session_store

    await wsc.connect()
    await wsc.disconnect()


@pytest.fixture
def websocket_comm(session_store) -> Generator[WebsocketCommunicator, None, None]:
    wsc = WebsocketCommunicator(
        HLAToolConsumer.as_asgi(),
        "ws/hla/",
    )
    wsc.scope["session"] = session_store
    yield wsc
    async_to_sync(wsc.disconnect)


@pytest.fixture
def channel_name() -> str:
    return "testing_channel"


@pytest.fixture
def channel_layer(session_store, channel_name: str):
    channel_layer = get_channel_layer()
    async_to_sync(channel_layer.group_add)(
        f"hla_tool_{session_store.session_key}", channel_name
    )
    return channel_layer


# These tests of `HLAToolConsumer.connect` also double as tests of
# `HLAToolConsumer.get_run_and_report_status`.


@asynccontextmanager
async def _connect_to_websocket(ws_comm: WebsocketCommunicator, expected_status: str):
    """
    Rehearse connecting to a websocket and do sanity checks on connection/disconnection.
    """
    success, details = await ws_comm.connect()
    assert success
    assert details is None
    assert await ws_comm.receive_json_from() == {"status": expected_status}
    try:
        yield
        assert await ws_comm.receive_nothing()
    finally:
        await ws_comm.wait()


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_connect_no_existing_run(websocket_comm: WebsocketCommunicator):
    async with _connect_to_websocket(websocket_comm, "no run found"):
        pass


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_connect_cancelled_run(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
):
    # Cancel the run:
    single_sequence_run.cancelled = True
    await single_sequence_run.asave()
    ssr_interp.status = Interpretation.STOPPED
    ssr_interp.start_time = datetime.now(tz=UTC)
    ssr_interp.end_time = datetime.now(tz=UTC)
    await ssr_interp.asave()

    async with _connect_to_websocket(websocket_comm, "run cancelled"):
        pass


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_connect_single_sequence_run_with_no_interpretation(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,  # run with no interpretation
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation complete"
    ):
        pass


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("mode", [Run.BATCH, Run.SINGLE_SEQUENCE])
async def test_connect_run_failed(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,  # run with no interpretation
    mode: Literal["batch", "single_sequence"],
):
    single_sequence_run.mode = mode
    single_sequence_run.failed = True
    single_sequence_run.failure_reason = "This is a test"
    await single_sequence_run.asave()
    async with _connect_to_websocket(websocket_comm, "run failed"):
        pass


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "status, start_time_exists, end_time_exists, expected_reply_status",
    [
        pytest.param(
            Interpretation.PENDING,
            False,
            False,
            "single sequence interpretation pending",
            id="pending",
        ),
        pytest.param(
            Interpretation.RUNNING,
            True,
            False,
            "single sequence interpretation running",
            id="running",
        ),
        pytest.param(
            Interpretation.COMPLETE,
            True,
            True,
            "single sequence interpretation complete",
            id="complete",
        ),
        pytest.param(
            Interpretation.NO_MATCHING_STANDARDS,
            True,
            True,
            "single sequence interpretation no matching standards",
            id="no_matching_standards",
        ),
        pytest.param(
            Interpretation.FAILED,
            True,
            True,
            "single sequence interpretation failed",
            id="failed",
        ),
        pytest.param(
            Interpretation.STOPPED,
            True,
            False,
            "single sequence interpretation stopped",
            id="stopped_after_starting",
        ),
        pytest.param(
            Interpretation.STOPPED,
            False,
            False,
            "single sequence interpretation stopped",
            id="stopped_before_starting",
        ),
    ],
)
async def test_connect_single_sequence_statuses(
    websocket_comm: WebsocketCommunicator,  # implicitly creates the session
    ssr_interp: Interpretation,  # implicitly creates the run
    status: str,
    start_time_exists: bool,
    end_time_exists: bool,
    expected_reply_status: str,
):
    ssr_interp.status = status
    if start_time_exists:
        ssr_interp.start_time = datetime.now(tz=UTC)
    if end_time_exists:
        ssr_interp.end_time = datetime.now(tz=UTC)
    await ssr_interp.asave()

    async with _connect_to_websocket(websocket_comm, expected_reply_status):
        pass


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "interp_status, start_time_exists, end_time_exists, expected_reply_status",
    [
        pytest.param(
            Interpretation.RUNNING,
            True,
            False,
            "batch interpretation running",
            id="running",
        ),
        pytest.param(
            Interpretation.COMPLETE,
            True,
            True,
            "batch interpretation complete",
            id="completed",
        ),
    ],
)
async def test_connect_batch_statuses(
    websocket_comm: WebsocketCommunicator,  # implicitly creates the session
    single_sequence_run: Run,
    ssr_interp: Interpretation,
    interp_status: str,
    start_time_exists: bool,
    end_time_exists: bool,
    expected_reply_status: str,
):
    # Dummy this up as a batch run:
    single_sequence_run.mode = Run.BATCH
    await single_sequence_run.asave()

    # Cancel the run:
    ssr_interp.status = interp_status
    if start_time_exists:
        ssr_interp.start_time = datetime.now(tz=UTC)
    if end_time_exists:
        ssr_interp.end_time = datetime.now(tz=UTC)
    await ssr_interp.asave()

    async with _connect_to_websocket(websocket_comm, expected_reply_status):
        pass


# Note that there is still one more branch in get_run_and_report_status that we
# haven't tested; we'll get to it in subsequent tests.  (This is the case where
# the run existed but was later deleted.)


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_but_no_run(websocket_comm: WebsocketCommunicator):
    async with _connect_to_websocket(websocket_comm, "no run found"):
        await websocket_comm.send_json_to({"instruction": "cancel"})
        # Nothing else happens; the context manager checks that the
        # consumer finishes correctly.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_run_already_deleted(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here to properly set up the run
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation pending"
    ):
        # Delete the run:
        await single_sequence_run.adelete()
        await websocket_comm.send_json_to({"instruction": "cancel"})
        # Nothing happens; the consumer finishes.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_run_already_cancelled(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here to properly set up the run
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation pending"
    ):
        # Cancel the run:
        single_sequence_run.cancelled = True
        await single_sequence_run.asave()

        await websocket_comm.send_json_to({"instruction": "cancel"})
        # Nothing happens; the consumer finishes.


@pytest.fixture
def complete_run(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
) -> Run:
    ssr_interp.start_time = datetime.now(tz=UTC)
    ssr_interp.save()
    ssr_interp.matching_allele_pairs.create(
        allele_1="B*10:11:12",
        allele_2="B*13:14:15",
        sequence="A" * 270 + "G" * 276,
    )
    ssr_interp.status = Interpretation.COMPLETE
    ssr_interp.end_time = datetime.now(tz=UTC)
    ssr_interp.save()
    return single_sequence_run


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_run_already_complete(
    websocket_comm: WebsocketCommunicator,
    complete_run: Run,  # needed for setup
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation complete"
    ):
        await websocket_comm.send_json_to({"instruction": "cancel"})
        # Nothing happens; the consumer finishes.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_run_actually_cancel_run(
    websocket_comm: WebsocketCommunicator,
    channel_name: str,
    channel_layer,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needed for setup
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation pending"
    ):
        await websocket_comm.send_json_to({"instruction": "cancel"})

        cancel_event = await channel_layer.receive(channel_name)
        assert cancel_event["type"] == "websocket_controller_run_cancelled"

        # It receives its own message:
        expected_response = {"status": "run cancelled"}
        response = await websocket_comm.receive_json_from()
        assert response == expected_response
        # Nothing else happens; the consumer finishes.

    await single_sequence_run.arefresh_from_db()
    assert single_sequence_run.cancelled == True


dummy_exon2_seq = "A" * 270
dummy_exon3_seq = "G" * 276
INPUT_FASTA = f"""\
> E12345-HLA_exon2
{dummy_exon2_seq}
> E12345-HLA_exon3
{dummy_exon3_seq}
"""


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("mode", ["batch", "single_sequence"])
async def test_receive_batch_or_single_sequence_run_still_in_progress(
    websocket_comm: WebsocketCommunicator,
    hla_allele_list: HLAAlleleList,
    ssr_interp: Interpretation,  # sets up the run too
    mode: JOB_INSTRUCTION_TYPE,
):
    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    expected_response = {"status": "single sequence interpretation pending"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    # Submit a "start job" message:
    await websocket_comm.send_json_to(
        {
            "instruction": mode,
            "hla_allele_list_key": hla_allele_list.pk,
            "locus": "B",
            "mismatch_tolerance": 0,
            "input_fasta": INPUT_FASTA,
        }
    )

    expected_response = {"status": "run still in progress"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    # Nothing else happens:
    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("mode", ["batch", "single_sequence"])
async def test_receive_batch_or_single_sequence_run_contains_no_interpretations(
    session_store,
    websocket_comm: WebsocketCommunicator,
    hla_allele_list: HLAAlleleList,
    mode: JOB_INSTRUCTION_TYPE,
):
    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    expected_response = {"status": "no run found"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    bad_length_fasta = textwrap.dedent(
        """\
        >_
        GCTCCCACTCCATGAGGTATTTCTTCACATCCGTGTCCCGGCCCGGCCGCGGGGAGCCCCGCTTCATCGCCGTGGGCTACGTGGACGACACGCAGTTCGTGCGGTTCGACAGCGACGCCGCGAGCCAGAAGATGGAGCCGCGGGCGCCGTGGATAGAGCAGGAGGGGCCGGAGTATTGGGACCAGGAGACACGGAATATGAAGGCCCACTCACAGACTGACCGAGCGAACCTGGGGACCCTGCGCGGCTACTACAACCAGAGCGAGGACGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGTTCTCACACCATCCAGATAATGTATGGCTGCGACGTGGGGCCGGACGGGCGCTTCCTCCGCGGGTACCGGCAGGACGCCTACGACGGCAAGGATTACATCGCCCTGAACGAGGACCTGCGCTCTTGGACCGCGGCGGACATGGCAGCTCAGATCACCAAGCGCAAGTGGGAGGCGGTCCATGCGGCGGAGCAGCGGAGAGTCTACCTGGAGGGCCGGTGCGTGGACGGGCTCCGCAGATACCTGGAGAACGGGAAGGAGACGCTGCAGCGCACGG
        """
    )

    # Submit a "start job" message:
    await websocket_comm.send_json_to(
        {
            "instruction": mode,
            "hla_allele_list_key": hla_allele_list.pk,
            "locus": "B",
            "mismatch_tolerance": 0,
            "input_fasta": bad_length_fasta,
        }
    )

    expected_response = {
        "status": "batch interpretation complete",
    }
    if mode == "single_sequence":
        expected_response = {
            "status": "single sequence input error",
            "type": "Sequence has incorrect length.",
        }
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    # Nothing else happens:
    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()

    if mode == "batch":
        # Get the run that it just created:
        run = await Run.objects.select_related("hla_allele_list").aget(
            session=session_store.session_key
        )
        assert await run.unmatched_exon2s.acount() == 0
        assert await run.unmatched_exon3s.acount() == 0
        assert await run.bad_length_samples.acount() == 1
        assert await run.samples_with_invalid_bases.acount() == 0
        assert await run.interpretations.acount() == 0
    else:
        assert await Run.objects.select_related("hla_allele_list").acount() == 0


# The next few tests will use these helpers:
async def _trigger_run(
    mode: JOB_INSTRUCTION_TYPE,
    hal: HLAAlleleList,
    ws_comm: WebsocketCommunicator,
):
    # Submit a "start job" message:
    await ws_comm.send_json_to(
        {
            "instruction": mode,
            "hla_allele_list_key": hal.pk,
            "locus": "B",
            "mismatch_tolerance": 0,
            "input_fasta": INPUT_FASTA,
        }
    )
    assert await ws_comm.receive_json_from() == {"status": "starting job"}


async def _run_triggered_helper(
    session_key: str,
    mode: JOB_INSTRUCTION_TYPE,
    ws_comm: WebsocketCommunicator,
    hal: HLAAlleleList,
    channel_name: str,
    cl,  # channel layer
):
    """
    Checks the result of triggering a run via the websocket.
    """
    # Get the run that it just created:
    run = await Run.objects.select_related("hla_allele_list").aget(session=session_key)

    assert run.creation_time is not None
    assert run.mode == mode
    assert run.locus == "B"
    assert run.hla_allele_list == hal
    assert not run.cancelled
    assert await run.unmatched_exon2s.acount() == 0
    assert await run.unmatched_exon3s.acount() == 0
    assert await run.bad_length_samples.acount() == 0
    assert await run.samples_with_invalid_bases.acount() == 0
    assert await run.interpretations.acount() == 1
    interp: Interpretation = await run.interpretations.afirst()
    assert interp.index == 0
    assert interp.name == "E12345-HLA"
    assert interp.status == Interpretation.PENDING
    assert interp.exon2 == dummy_exon2_seq
    assert interp.exon3 == dummy_exon3_seq
    assert interp.intron == ""
    assert interp.mismatch_tolerance == 0

    # The consumer should now signal a worker:
    process_run_event = await cl.receive("hla_worker")
    assert process_run_event["type"] == "worker_process_run"
    assert process_run_event["run_id"] == run.id

    # Then it signals all websocket consumers, including itself:
    progress_reported_event = await cl.receive(channel_name)
    assert progress_reported_event["type"] == "websocket_controller_progress_reported"

    status_msg = "single sequence interpretation pending"
    if mode == "batch":
        status_msg = "batch interpretation running"
    assert await ws_comm.receive_json_from() == {"status": status_msg}


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("mode", ["batch", "single_sequence"])
async def test_receive_batch_or_single_sequence_run_no_existing_run(
    websocket_comm: WebsocketCommunicator,
    channel_name: str,
    channel_layer,
    session_store,
    hla_allele_list: HLAAlleleList,
    mode: JOB_INSTRUCTION_TYPE,
):
    async with _connect_to_websocket(websocket_comm, "no run found"):
        await _trigger_run(mode, hla_allele_list, websocket_comm)
        await _run_triggered_helper(
            session_store.session_key,
            mode,
            websocket_comm,
            hla_allele_list,
            channel_name,
            channel_layer,
        )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("mode", ["batch", "single_sequence"])
async def test_receive_batch_or_single_sequence_run_with_cancelled_run(
    websocket_comm: WebsocketCommunicator,
    channel_name: str,
    channel_layer,
    session_store,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
    hla_allele_list: HLAAlleleList,
    mode: JOB_INSTRUCTION_TYPE,
):
    # Cancel the run:
    ssr_interp.start_time = datetime.now(tz=UTC)
    await ssr_interp.asave()
    single_sequence_run.cancelled = True
    await single_sequence_run.asave()
    ssr_interp.status = Interpretation.STOPPED
    ssr_interp.end_time = datetime.now(tz=UTC)
    await ssr_interp.asave()

    async with _connect_to_websocket(websocket_comm, "run cancelled"):
        await _trigger_run(mode, hla_allele_list, websocket_comm)

        # Check that the existing run is gone:
        with pytest.raises(Run.DoesNotExist):
            await single_sequence_run.arefresh_from_db()

        await _run_triggered_helper(
            session_store.session_key,
            mode,
            websocket_comm,
            hla_allele_list,
            channel_name,
            channel_layer,
        )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("mode", ["batch", "single_sequence"])
async def test_receive_batch_or_single_sequence_run_with_finished_run(
    websocket_comm: WebsocketCommunicator,
    channel_name: str,
    channel_layer,
    session_store,
    complete_run: Run,
    hla_allele_list: HLAAlleleList,
    mode: JOB_INSTRUCTION_TYPE,
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation complete"
    ):
        await _trigger_run(mode, hla_allele_list, websocket_comm)

        # Check that the existing run is gone:
        with pytest.raises(Run.DoesNotExist):
            await complete_run.arefresh_from_db()

        await _run_triggered_helper(
            session_store.session_key,
            mode,
            websocket_comm,
            hla_allele_list,
            channel_name,
            channel_layer,
        )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("mode", ["batch", "single_sequence"])
async def test_receive_batch_or_single_sequence_run_with_run_deleted_just_beforehand(
    websocket_comm: WebsocketCommunicator,
    channel_name: str,
    channel_layer,
    session_store,
    complete_run: Run,
    hla_allele_list: HLAAlleleList,
    mode: JOB_INSTRUCTION_TYPE,
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation complete"
    ):
        # Delete the run:
        await complete_run.adelete()

        await _trigger_run(mode, hla_allele_list, websocket_comm)
        await _run_triggered_helper(
            session_store.session_key,
            mode,
            websocket_comm,
            hla_allele_list,
            channel_name,
            channel_layer,
        )


# The above tests were also indirectly tests of `create_run`.  Now, we test that
# method more specifically.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_create_run_batch_mode(
    websocket_comm: WebsocketCommunicator,
    channel_name: str,
    channel_layer,
    session_store,
    hla_allele_list: HLAAlleleList,
):
    # This data mimics the testing of `utils.pair_exons`.
    # * "E3_full" is the wrong length
    # * "E5_exon3" is the wrong length
    # * "E5_exon2" will go unmatched
    # * "E7_exon3_short" goes unmatched
    # * "E8_exon2" has a bad base
    input_fasta = textwrap.dedent(
        f"""\
        >E1_full_short
        {HLA_STANDARDS["B"].exon2[15:] + "A" * 241 + HLA_STANDARDS["B"].exon3[0:265]}
        >E2_exon2_short
        {HLA_STANDARDS["B"].exon2[0:250]}
        >E3_full
        {HLA_STANDARDS["B"].exon2[15:] + "A" * 241 + HLA_STANDARDS["B"].exon3}
        >E2_exon3
        {HLA_STANDARDS["B"].exon3}
        >E4_full
        {HLA_STANDARDS["B"].exon2 + "A" * 241 + HLA_STANDARDS["B"].exon3}
        >E5_exon3
        {HLA_STANDARDS["B"].exon3[0:200]}
        >E6_exon2
        {HLA_STANDARDS["B"].exon2}
        >E5_exon2
        {HLA_STANDARDS["B"].exon2}
        >E6_exon3
        {HLA_STANDARDS["B"].exon3}
        >E7_exon3_short
        {"A" * 270}
        >E8_exon2
        {"A" * 100 + "Z" + "A" * 169}
        """
    )

    async with _connect_to_websocket(websocket_comm, "no run found"):
        # Submit a "start job" message:
        await websocket_comm.send_json_to(
            {
                "instruction": "batch",
                "hla_allele_list_key": hla_allele_list.pk,
                "locus": "B",
                "mismatch_tolerance": 0,
                "input_fasta": input_fasta,
            }
        )
        assert await websocket_comm.receive_json_from() == {"status": "starting job"}

        # Check that the run was correctly made.
        run = await Run.objects.select_related("hla_allele_list").aget(
            session=session_store.session_key
        )

        assert run.creation_time is not None
        assert run.mode == "batch"
        assert run.locus == "B"
        assert run.hla_allele_list == hla_allele_list
        assert not run.cancelled
        assert await run.unmatched_exon2s.acount() == 1
        await run.unmatched_exon2s.aget(name="E5_exon2")

        assert await run.unmatched_exon3s.acount() == 1
        await run.unmatched_exon3s.aget(name="E7_exon3_short")

        assert await run.bad_length_samples.acount() == 2
        await run.bad_length_samples.aget(
            name="E3_full", sequence_length=255 + 241 + 276
        )
        await run.bad_length_samples.aget(name="E5_exon3", sequence_length=200)

        assert await run.samples_with_invalid_bases.acount() == 1
        await run.samples_with_invalid_bases.aget(name="E8_exon2")

        assert await run.interpretations.acount() == 4
        expected_interps = {
            "E1_full_short": {
                "exon2": "N" * 15 + HLA_STANDARDS["B"].exon2[15:],
                "intron": "A" * 241,
                "exon3": HLA_STANDARDS["B"].exon3[0:265] + "N" * 11,
            },
            "E2": {
                "exon2": HLA_STANDARDS["B"].exon2[0:250] + "N" * 20,
                "intron": "",
                "exon3": HLA_STANDARDS["B"].exon3,
            },
            "E4_full": {
                "exon2": HLA_STANDARDS["B"].exon2,
                "intron": "A" * 241,
                "exon3": HLA_STANDARDS["B"].exon3,
            },
            "E6": {
                "exon2": HLA_STANDARDS["B"].exon2,
                "intron": "",
                "exon3": HLA_STANDARDS["B"].exon3,
            },
        }

        indices_assigned: list[int] = []
        for name, expected_raw_interp in expected_interps.items():
            interp: Interpretation = await run.interpretations.aget(name=name)
            assert interp.name == name
            assert interp.status == Interpretation.PENDING
            assert interp.exon2 == expected_raw_interp["exon2"]
            assert interp.intron == expected_raw_interp["intron"]
            assert interp.exon3 == expected_raw_interp["exon3"]
            assert interp.mismatch_tolerance == 0
            indices_assigned.append(interp.index)

        assert [0, 1, 2, 3] == sorted(indices_assigned)

        # The consumer should now signal a worker:
        process_run_event = await channel_layer.receive("hla_worker")
        assert process_run_event["type"] == "worker_process_run"
        assert process_run_event["run_id"] == run.id

        # Then it signals all websocket consumers, including itself:
        progress_reported_event = await channel_layer.receive(channel_name)
        assert (
            progress_reported_event["type"] == "websocket_controller_progress_reported"
        )

        assert await websocket_comm.receive_json_from() == {
            "status": "batch interpretation running"
        }


# These are test cases for the next two tests:
single_sequence_mode_bad_cases_test_cases = [
    pytest.param(
        "B",
        textwrap.dedent(
            f"""\
            >_exon2
            {HLA_STANDARDS["B"].exon2}
            """
        ),
        "Could not process an unmatched exon 2 sequence.",
        id="unmatched_exon2",
    ),
    pytest.param(
        "C",
        textwrap.dedent(
            f"""\
            >_exon3
            {HLA_STANDARDS["C"].exon3}
            """
        ),
        "Could not process an unmatched exon 3 sequence.",
        id="unmatched_exon3",
    ),
    pytest.param(
        "A",
        textwrap.dedent(
            f"""\
            >_
            {HLA_STANDARDS["A"].exon2[0:200] + "A" * 241 + HLA_STANDARDS["A"].exon3}
            """
        ),
        "Sequence has incorrect length.",
        id="incorrect_length",
    ),
    pytest.param(
        "B",
        textwrap.dedent(
            f"""\
            >_exon2
            {"A" * 100 + "Z" + "A" * 169}
            >_exon3
            {HLA_STANDARDS["B"].exon3}
            """
        ),
        "Sequence contains invalid bases.",
        id="invalid_bases_separate_exons",
    ),
    pytest.param(
        "B",
        textwrap.dedent(
            f"""\
            >_
            {"A" * 100 + "Z" + "A" * 169 + "A" * 241 + HLA_STANDARDS["B"].exon3}
            """
        ),
        "Sequence contains invalid bases.",
        id="invalid_bases_full_sequence",
    ),
    pytest.param(
        "B",
        textwrap.dedent(
            f"""\
            >E1_exon2
            {HLA_STANDARDS["B"].exon2}
            >E1_exon3
            {HLA_STANDARDS["B"].exon3}
            >E2_exon2
            {HLA_STANDARDS["B"].exon2}
            >E2_exon3
            {HLA_STANDARDS["B"].exon3}
            """
        ),
        "Input contains too many samples.",
        id="too_many_samples_separate_exons",
    ),
    pytest.param(
        "A",
        textwrap.dedent(
            f"""\
            >E1
            {HLA_STANDARDS["A"].exon2 + "A" * 241 + HLA_STANDARDS["A"].exon3}
            >E2
            {HLA_STANDARDS["A"].exon2 + "A" * 241 + HLA_STANDARDS["A"].exon3}
            """
        ),
        "Input contains too many samples.",
        id="too_many_samples_full_sequences",
    ),
    pytest.param(
        "B",
        textwrap.dedent(
            f"""\
            >E1_exon2
            {HLA_STANDARDS["B"].exon2}
            >E1_exon3
            {HLA_STANDARDS["B"].exon3}
            >E2
            {HLA_STANDARDS["B"].exon2 + "A" * 241 + HLA_STANDARDS["B"].exon3}
            """
        ),
        "Input contains too many samples.",
        id="too_many_samples_one_separate_exons_one_full",
    ),
]


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "locus, input_fasta, expected_error_message",
    single_sequence_mode_bad_cases_test_cases,
)
async def test_create_run_single_sequence_mode_bad_cases(
    websocket_comm: WebsocketCommunicator,
    session_store,
    locus: HLA_LOCUS,
    input_fasta: str,
    expected_error_message: str,
    hla_allele_list: HLAAlleleList,
):
    async with _connect_to_websocket(websocket_comm, "no run found"):
        # Submit a "start job" message:
        await websocket_comm.send_json_to(
            {
                "instruction": "single_sequence",
                "hla_allele_list_key": hla_allele_list.pk,
                "locus": locus,
                "mismatch_tolerance": 0,
                "input_fasta": input_fasta,
            }
        )
        assert await websocket_comm.receive_json_from() == {
            "status": "single sequence input error",
            "type": expected_error_message,
        }

        # Check that no run is created:
        with pytest.raises(Run.DoesNotExist):
            await Run.objects.aget(session=session_store.session_key)


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "locus, input_fasta, expected_error_message",
    single_sequence_mode_bad_cases_test_cases,
)
async def test_create_run_single_sequence_mode_bad_cases_with_existing_complete_run(
    websocket_comm: WebsocketCommunicator,
    complete_run: Run,
    session_store,
    locus: HLA_LOCUS,
    input_fasta: str,
    expected_error_message: str,
    hla_allele_list: HLAAlleleList,
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation complete"
    ):
        # Submit a "start job" message:
        await websocket_comm.send_json_to(
            {
                "instruction": "single_sequence",
                "hla_allele_list_key": hla_allele_list.pk,
                "locus": locus,
                "mismatch_tolerance": 0,
                "input_fasta": input_fasta,
            }
        )
        assert await websocket_comm.receive_json_from() == {
            "status": "single sequence input error",
            "type": expected_error_message,
        }

        # Check that the original run still exists:
        assert await Run.objects.aget(session=session_store.session_key) == complete_run


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize("locus", ["A", "B", "C"])
@pytest.mark.parametrize("mode", ["batch", "single_sequence"])
async def test_create_run_single_sequence_mode_existing_run_properly_restored_after_bad_input(
    websocket_comm: WebsocketCommunicator,
    complete_run: Run,
    session_store,
    hla_allele_list: HLAAlleleList,
    channel_name: str,
    channel_layer,
    locus: HLA_LOCUS,
    mode: JOB_INSTRUCTION_TYPE,
):
    """
    Check that the Consumer's `self.run` is properly restored after a bad input.
    """
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation complete"
    ):
        # Submit a "start job" message:
        await websocket_comm.send_json_to(
            {
                "instruction": "single_sequence",
                "hla_allele_list_key": hla_allele_list.pk,
                "locus": locus,
                "mismatch_tolerance": 0,
                "input_fasta": ">E1\nAAAA",  # bad length input
            }
        )
        assert await websocket_comm.receive_json_from() == {
            "status": "single sequence input error",
            "type": "Sequence has incorrect length.",
        }

        # Check that the original run still exists:
        assert await Run.objects.aget(session=session_store.session_key) == complete_run

        # Now try again with a good input.  If the Consumer's `self.run` is not
        # properly restored after the bad input, this would fail:
        await _trigger_run(mode, hla_allele_list, websocket_comm)
        await _run_triggered_helper(
            session_store.session_key,
            mode,
            websocket_comm,
            hla_allele_list,
            channel_name,
            channel_layer,
        )

        # The original run should be gone now:
        # Check that the existing run is gone:
        with pytest.raises(Run.DoesNotExist):
            await complete_run.arefresh_from_db()


# Next, tests of the signals the consumer receives on the channel layer (rather
# than from the websocket).  In these tests, note the use of `send_input`
# rather than `send_to` or `send_json_to`.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_websocket_controller_run_cancelled(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needed for setup
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation pending"
    ):
        # Cancel the run:
        single_sequence_run.cancelled = True
        await single_sequence_run.asave()

        # Another HLAToolConsumer signals on the channel layer:
        await websocket_comm.send_input({"type": "websocket_controller_run_cancelled"})

        assert await websocket_comm.receive_json_from() == {"status": "run cancelled"}


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_websocket_controller_run_cancelled_no_existing_run(
    websocket_comm: WebsocketCommunicator,
):
    async with _connect_to_websocket(websocket_comm, "no run found"):
        # Another HLAToolConsumer signals on the channel layer:
        await websocket_comm.send_input({"type": "websocket_controller_run_cancelled"})
        # Nothing happens:
        assert await websocket_comm.receive_nothing()


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_websocket_controller_worker_started_run(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needed for setup
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation pending"
    ):
        # The worker starts the interpretation:
        single_sequence_run.worker_channel_name = "foobarbaz"
        await single_sequence_run.asave()
        ssr_interp.start_time = datetime.now(tz=UTC)
        ssr_interp.status = Interpretation.RUNNING
        await ssr_interp.asave()

        # The worker signals on the channel layer:
        await websocket_comm.send_input(
            {
                "type": "websocket_controller_worker_started_run",
                "worker_channel_name": "foobarbaz",
            }
        )

        assert await websocket_comm.receive_json_from() == {"status": "job started"}


# This doubles as the last test of `get_run_and_report_status`.
@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_websocket_controller_progress_reported(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needed for setup
):
    async with _connect_to_websocket(
        websocket_comm, "single sequence interpretation pending"
    ):
        # Delete the run:
        await single_sequence_run.adelete()

        # The worker (or another HLAToolConsumer) signals on the channel layer.
        # If this happened for real, it would be due to a cancellation in another tab,
        # say, at just the right time.
        await websocket_comm.send_input(
            {"type": "websocket_controller_progress_reported"}
        )

        assert await websocket_comm.receive_json_from() == {"status": "run deleted"}
