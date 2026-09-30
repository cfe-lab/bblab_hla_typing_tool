from collections.abc import Generator
from contextlib import asynccontextmanager
from datetime import UTC, datetime

import pytest
from asgiref.sync import async_to_sync
from channels.layers import get_channel_layer
from channels.testing import WebsocketCommunicator
from django.contrib.sessions.models import Session

from .consumers import JOB_INSTRUCTION_TYPE, HLAToolConsumer
from .models import HLAAlleleList, Interpretation, Run
from .tests_utils import HLA_STANDARDS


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
            "batch interpretation completed",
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
# FIXME actually do this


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
    run_started_event = await cl.receive(channel_name)
    assert run_started_event["type"] == "websocket_controller_run_started"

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


# The above tests were also indirectly tests of `create_run`.  Now, we test that
# method more specifically.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_create_run(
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
    input_fasta = f"""\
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
        run_started_event = await channel_layer.receive(channel_name)
        assert run_started_event["type"] == "websocket_controller_run_started"

        assert await websocket_comm.receive_json_from() == {
            "status": "batch interpretation running"
        }
