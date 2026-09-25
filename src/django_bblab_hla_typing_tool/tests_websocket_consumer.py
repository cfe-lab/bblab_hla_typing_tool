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


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_connect_no_existing_run(websocket_comm: WebsocketCommunicator):
    success, details = await websocket_comm.connect()
    assert success
    assert details is None
    # There is no existing run associated with the session, so we expect no
    # immediate "reply":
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
