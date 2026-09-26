from collections.abc import Generator
from datetime import UTC, datetime

import pytest
from asgiref.sync import async_to_sync
from channels.layers import get_channel_layer
from channels.testing import WebsocketCommunicator
from django.contrib.sessions.models import Session

from .consumers import HLAToolConsumer
from .models import Interpretation, Run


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


# These tests of `HLAToolConsumer.connect` also double as tests of
# `HLAToolConsumer.get_run_and_report_status`.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_connect_no_existing_run(websocket_comm: WebsocketCommunicator):
    success, details = await websocket_comm.connect()
    assert success
    assert details is None
    # There is no existing run associated with the session:
    expected_response = {"status": "no run found"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()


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

    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    # There's a cancelled run, so we expect back:
    expected_response = {"status": "run cancelled"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()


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

    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    expected_response = {"status": expected_reply_status}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()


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

    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    expected_response = {"status": expected_reply_status}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()


# Note that there is still one more branch in get_run_and_report_status that we
# haven't tested; we'll get to it in subsequent tests.
# FIXME actually do this


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_but_no_run(websocket_comm: WebsocketCommunicator):
    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    expected_response = {"status": "no run found"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    await websocket_comm.send_json_to({"instruction": "cancel"})

    # Nothing happens:
    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_run_already_deleted(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here to properly set up the run
):
    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    expected_response = {"status": "single sequence interpretation pending"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    # Delete the run:
    await single_sequence_run.adelete()

    await websocket_comm.send_json_to({"instruction": "cancel"})

    # Nothing happens:
    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_receive_cancel_run_already_cancelled(
    websocket_comm: WebsocketCommunicator,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here to properly set up the run
):
    success, details = await websocket_comm.connect()
    assert success
    assert details is None

    expected_response = {"status": "single sequence interpretation pending"}
    response = await websocket_comm.receive_json_from()
    assert response == expected_response

    # Cancel the run:
    single_sequence_run.cancelled = True
    await single_sequence_run.asave()

    await websocket_comm.send_json_to({"instruction": "cancel"})

    # Nothing happens:
    assert await websocket_comm.receive_nothing()
    await websocket_comm.wait()
