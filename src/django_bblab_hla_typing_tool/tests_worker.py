from collections.abc import Generator
from dataclasses import dataclass
from pathlib import Path
from unittest.mock import MagicMock, call

import pydantic
import pytest
import yaml
from channels.layers import get_channel_layer
from channels.testing import ApplicationCommunicator
from hla_algorithm.models import MatchingAllelePair
from hla_algorithm.utils import HLA_LOCUS, bin2nuc

from .consumers import HLAToolWorkerConsumer
from .models import DbMatchingAllelePair, Interpretation, Run

with open(Path(__file__).parent / "testing" / "testing_hla_standards.yaml") as f:
    testing_standards = yaml.safe_load(f)["standards"]


@pytest.fixture
def worker_comm(session_store) -> ApplicationCommunicator:
    return ApplicationCommunicator(
        HLAToolWorkerConsumer.as_asgi(),
        {"session": session_store},
    )


@pytest.mark.asyncio
async def prepared_channel_layer(
    session_pk: int, channel_name: str = "testing_channel"
):
    """
    Prepare the channel layer that our worker will send messages on.
    """
    channel_layer = get_channel_layer()
    await channel_layer.group_add(f"hla_tool_{session_pk}", channel_name)
    return channel_layer


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "locus, exon2, exon3, allele_1, allele_2",
    [
        pytest.param(
            "B",
            testing_standards["B"][0]["exon2"],
            testing_standards["B"][0]["exon3"],
            testing_standards["B"][0]["name"],
            testing_standards["B"][0]["name"],
            id="b070201g",
        ),
        pytest.param(
            "B",
            testing_standards["B"][1]["exon2"],
            testing_standards["B"][1]["exon3"],
            testing_standards["B"][1]["name"],
            testing_standards["B"][1]["name"],
            id="b150101g",
        ),
        pytest.param(
            "B",
            testing_standards["B"][2]["exon2"],
            testing_standards["B"][2]["exon3"],
            testing_standards["B"][2]["name"],
            testing_standards["B"][2]["name"],
            id="b570101g",
        ),
        pytest.param(
            "A",
            testing_standards["A"][0]["exon2"],
            testing_standards["A"][0]["exon3"],
            testing_standards["A"][0]["name"],
            testing_standards["A"][0]["name"],
            id="a010101g",
        ),
        pytest.param(
            "C",
            testing_standards["C"][0]["exon2"],
            testing_standards["C"][0]["exon3"],
            testing_standards["C"][0]["name"],
            testing_standards["C"][0]["name"],
            id="c010201g",
        ),
    ],
)
async def test_single_sequence(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
    worker_comm: ApplicationCommunicator,
    locus: HLA_LOCUS,
    exon2: str,
    exon3: str,
    allele_1: str,
    allele_2: str,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(
        single_sequence_run.session.pk, channel_name
    )

    single_sequence_run.locus = locus
    await single_sequence_run.asave()
    # Give the interpretation a real sequence to process:
    ssr_interp.exon2 = exon2
    ssr_interp.exon3 = exon3
    await ssr_interp.asave()

    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": single_sequence_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Next, we expect (after some processing) that a single match was found:
    match_found_event = await channel_layer.receive(channel_name)
    assert match_found_event["type"] == "websocket_controller_progress_reported"
    assert match_found_event["description"] == "matching allele pair found"

    # And another because the interpretation is now complete.
    interp_done_event = await channel_layer.receive(channel_name)
    assert interp_done_event["type"] == "websocket_controller_progress_reported"
    assert interp_done_event["description"] == "interpretation finished"
    assert interp_done_event["name"] == "Dummy interpretation"
    assert interp_done_event["index"] == 1

    # The worker should then exit:
    await worker_comm.wait()

    # Check that the interpretation is complete.
    await ssr_interp.arefresh_from_db()
    assert ssr_interp.status == Interpretation.COMPLETE
    assert await ssr_interp.matching_allele_pairs.acount() == 1
    match: DbMatchingAllelePair = await ssr_interp.matching_allele_pairs.afirst()
    assert match.allele_1 == allele_1
    assert match.allele_2 == allele_2
    assert match.sequence == exon2 + exon3


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_batch(
    db,
    batch_run: Run,
    worker_comm: ApplicationCommunicator,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    # Some interpretations to chew on:
    interpretations: list[Interpretation] = []
    for idx, std in enumerate(testing_standards["B"]):
        curr_interp = await batch_run.interpretations.acreate(
            index=idx + 1,
            name=f"Dummy interpretation {idx + 1}",
            status=Interpretation.PENDING,
            exon2=std["exon2"],
            exon3=std["exon3"],
        )
        interpretations.append(curr_interp)

    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    for idx in range(len(testing_standards["B"])):
        # We expect (after some processing) that a single match was found:
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

        # The interpretation is then complete.
        interp_done_event = await channel_layer.receive(channel_name)
        assert interp_done_event["type"] == "websocket_controller_progress_reported"
        assert interp_done_event["description"] == "interpretation finished"
        assert interp_done_event["name"] == f"Dummy interpretation {idx + 1}"
        assert interp_done_event["index"] == idx + 1

    # The worker should then exit:
    await worker_comm.wait()

    # Check that the interpretations are as we expect:
    for idx, interp in enumerate(interpretations):
        expected_standard = testing_standards["B"][idx]
        await interp.arefresh_from_db()
        assert interp.status == Interpretation.COMPLETE
        assert await interp.matching_allele_pairs.acount() == 1
        match: DbMatchingAllelePair = await interp.matching_allele_pairs.afirst()
        assert match.allele_1 == expected_standard["name"]
        assert match.allele_2 == expected_standard["name"]
        assert match.sequence == expected_standard["exon2"] + expected_standard["exon3"]


# To test the worker more deeply, we set up mocks to pretend to be the HLA
# algorithm and manipulate the flow of the code.


@dataclass
class MockHLAStuff:
    klass: MagicMock
    instance: MagicMock
    standards_values: dict[HLA_LOCUS, MagicMock]


@pytest.fixture
def mock_hla_algorithm_stuff(mocker) -> MockHLAStuff:
    # Patch out the HLAAlgorithm class, in particular the constructor...
    mock_class = mocker.patch("django_bblab_hla_typing_tool.consumers.HLAAlgorithm")
    # ... and create an object to return that we can mess with to get our
    # desired behaviour.
    mock_instance = MagicMock()
    mock_class.return_value = mock_instance

    # This will typically be accessed in our tests:
    mock_instance.hla_standards = {}

    mock_standards_values: dict[HLA_LOCUS, MagicMock] = {
        "A": MagicMock(),
        "B": MagicMock(),
        "C": MagicMock(),
    }
    for locus in ("A", "B", "C"):
        curr_standards = MagicMock()
        curr_standards.values.return_value = mock_standards_values[locus]
        mock_instance.hla_standards[locus] = curr_standards

    # A default non-trivial return value for when we find matching standards.
    mock_instance.get_matching_standards.return_value = [MagicMock()]

    return MockHLAStuff(
        mock_class,
        mock_instance,
        mock_standards_values,
    )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_no_matching_standards(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(
        single_sequence_run.session.pk, channel_name
    )

    # Our script is that we start the interpretation and find no matching
    # standards.
    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_b_standards_values = mock_hla_algorithm_stuff.standards_values["B"]
    mock_hla_algorithm_instance.get_matching_standards.return_value = []

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "session_key": single_sequence_run.session.pk,
            "run_id": single_sequence_run.id,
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
    await worker_comm.wait()

    mock_hla_algorithm_instance.get_matching_standards.assert_called_once_with(
        (1,) * 270 + (4,) * 276,
        mock_b_standards_values,
        mismatch_threshold=5,
    )
    mock_hla_algorithm_instance.combine_standards_stepper.assert_not_called()
    await ssr_interp.arefresh_from_db()
    assert ssr_interp.status == Interpretation.NO_MATCHING_STANDARDS
    assert ssr_interp.end_time is not None


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "iterations_before_delete",
    [0, 1, 2, 5],
)
async def test_interpretation_deleted(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here for setup purposes
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    iterations_before_delete: int,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(
        single_sequence_run.session.pk, channel_name
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_b_standards_values = mock_hla_algorithm_stuff.standards_values["B"]

    # Recall that mock_hla_algorithm_instance.get_matching_standards already
    # has a sensible dummy return value for testing defined.

    # We define a fake "stepper" which will delete the run (and therefore also
    # the interpretation) after the specified number of iterations.
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        for idx in range(iterations_before_delete):
            yield MatchingAllelePair(
                allele_1=f"B*{idx + 1}:01",
                allele_2=f"B*{idx + 1}:02",
                standard_bin=(1,) * idx + (2,) + (1,) * (269 - idx) + (4,) * 276,
                mismatch_count=1,
            )
        single_sequence_run.delete()
        yield MatchingAllelePair(
            allele_1=f"B*{iterations_before_delete + 1}:01",
            allele_2=f"B*{iterations_before_delete + 1}:02",
            standard_bin=(
                (1,) * iterations_before_delete
                + (2,)
                + (1,) * (269 - iterations_before_delete)
                + (4,) * 276
            ),
            mismatch_count=1,
        )

    mock_alg_stepper = MagicMock()
    mock_hla_algorithm_instance.combine_standards_stepper.return_value = (
        mock_alg_stepper
    )
    mock_alg_stepper.__iter__.return_value = fake_stepper()

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": single_sequence_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Iterations before the deletion:
    for _ in range(iterations_before_delete):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # Then the deletion occurs:
    interp_dne_event = await channel_layer.receive(channel_name)
    assert interp_dne_event["type"] == "websocket_controller_progress_reported"
    assert interp_dne_event["description"] == "run disappeared"

    # The worker should then exit:
    await worker_comm.wait()

    mock_hla_algorithm_instance.get_matching_standards.assert_called_once_with(
        (1,) * 270 + (4,) * 276,
        mock_b_standards_values,
        mismatch_threshold=5,
    )

    mock_hla_algorithm_instance.combine_standards_stepper.assert_called_once_with(
        mock_hla_algorithm_instance.get_matching_standards.return_value,
        (1,) * 270 + (4,) * 276,
        0,
    )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "iterations_before_failure",
    [0, 1, 2, 5],
)
async def test_interpretation_failed(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here for setup purposes
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    iterations_before_failure: int,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(
        single_sequence_run.session.pk, channel_name
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_b_standards_values = mock_hla_algorithm_stuff.standards_values["B"]

    # Recall that mock_hla_algorithm_instance.get_matching_standards already
    # has a sensible dummy return value for testing defined.

    # We define a fake "stepper" which will raise an exception after the
    # specified number of iterations.
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        for idx in range(iterations_before_failure):
            yield MatchingAllelePair(
                allele_1=f"B*{idx + 1}:01",
                allele_2=f"B*{idx + 1}:02",
                standard_bin=(1,) * idx + (2,) + (1,) * (269 - idx) + (4,) * 276,
                mismatch_count=1,
            )
        raise RuntimeError("Testing exception handling")

    mock_alg_stepper = MagicMock()
    mock_hla_algorithm_instance.combine_standards_stepper.return_value = (
        mock_alg_stepper
    )
    mock_alg_stepper.__iter__.return_value = fake_stepper()

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": single_sequence_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Iterations before the failure:
    for _ in range(iterations_before_failure):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # Then the failure occurs:
    interp_dne_event = await channel_layer.receive(channel_name)
    assert interp_dne_event["type"] == "websocket_controller_progress_reported"
    assert interp_dne_event["description"] == "worker failure"

    # The worker should then exit:
    with pytest.raises(RuntimeError, match="Testing exception handling"):
        await worker_comm.wait()

    mock_hla_algorithm_instance.get_matching_standards.assert_called_once_with(
        (1,) * 270 + (4,) * 276,
        mock_b_standards_values,
        mismatch_threshold=5,
    )

    mock_hla_algorithm_instance.combine_standards_stepper.assert_called_once_with(
        mock_hla_algorithm_instance.get_matching_standards.return_value,
        (1,) * 270 + (4,) * 276,
        0,
    )

    await ssr_interp.arefresh_from_db()
    assert ssr_interp.status == Interpretation.FAILED
    assert ssr_interp.start_time is not None
    assert ssr_interp.end_time is not None
    assert await ssr_interp.matching_allele_pairs.acount() == iterations_before_failure

    # Check that all the pairs we expect are there.
    for idx in range(iterations_before_failure):
        await ssr_interp.matching_allele_pairs.aget(
            allele_1=f"B*{idx + 1}:01",
            allele_2=f"B*{idx + 1}:02",
            sequence="A" * idx + "C" + "A" * (269 - idx) + "G" * 276,
        )

    await single_sequence_run.arefresh_from_db()
    assert single_sequence_run.failed
    assert single_sequence_run.failure_reason == "Testing exception handling"


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_worker_failed_before_run_set_up(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here for setup purposes
    worker_comm: ApplicationCommunicator,
):
    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": "this should be an int and causes a failure",
        }
    )

    # The failure occurs before the worker knows what run it's serving, so
    # cannot signal a failure through the DB or through the channel layer.
    # The worker should then exit:
    with pytest.raises(pydantic.ValidationError):
        await worker_comm.wait()

    # The interpretation should be untouched
    await ssr_interp.arefresh_from_db()
    assert ssr_interp.status == Interpretation.PENDING
    assert ssr_interp.start_time is None
    assert ssr_interp.end_time is None
    assert await ssr_interp.matching_allele_pairs.acount() == 0

    await single_sequence_run.arefresh_from_db()
    assert not single_sequence_run.failed
    assert single_sequence_run.failure_reason == ""


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_worker_failed_outside_of_interpretation(
    db,
    mocker,
    single_sequence_run: Run,
    ssr_interp: Interpretation,  # needs to be here for setup purposes
    worker_comm: ApplicationCommunicator,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(
        single_sequence_run.session.pk, channel_name
    )

    # Fiddle with this method to cause it to fail:
    mocker.patch(
        "django_bblab_hla_typing_tool.consumers.HLAAlgorithm.read_hla_standards",
        side_effect=RuntimeError("Testing failure outside of interpretation"),
    )

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": single_sequence_run.pk,
        }
    )

    # The failure occurs after the worker is "set up" with a Run, so it signals
    # the failure through the DB and the channel layer.
    failure_event = await channel_layer.receive(channel_name)
    assert failure_event["type"] == "websocket_controller_progress_reported"
    assert failure_event["description"] == "worker failure"

    # The worker should then exit:
    with pytest.raises(RuntimeError):
        await worker_comm.wait()

    # The interpretation should be untouched:
    await ssr_interp.arefresh_from_db()
    assert ssr_interp.status == Interpretation.PENDING
    assert ssr_interp.start_time is None
    assert ssr_interp.end_time is None
    assert await ssr_interp.matching_allele_pairs.acount() == 0

    # The run should be marked as failed:
    await single_sequence_run.arefresh_from_db()
    assert single_sequence_run.failed
    assert (
        single_sequence_run.failure_reason
        == "Testing failure outside of interpretation"
    )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "iterations_before_cancel",
    [0, 1, 2, 5],
)
async def test_run_cancelled(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    iterations_before_cancel: int,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(
        single_sequence_run.session.pk, channel_name
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_b_standards_values = mock_hla_algorithm_stuff.standards_values["B"]

    # We define a fake "stepper" which will cancel the run after the desired
    # number of iterations.  (Here we're assuming that iterations_before_cancel
    # should always be less than 270.)
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        curr_match: MatchingAllelePair | None = None
        for idx in range(iterations_before_cancel):
            if curr_match is not None:
                # Check that the previous one was properly added:
                ssr_interp.matching_allele_pairs.get(
                    allele_1=curr_match.allele_1,
                    allele_2=curr_match.allele_2,
                    sequence=bin2nuc(curr_match.standard_bin),
                )
            curr_match = MatchingAllelePair(
                allele_1=f"B*{idx + 1}:01",
                allele_2=f"B*{idx + 1}:02",
                standard_bin=(1,) * idx + (2,) + (1,) * (269 - idx) + (4,) * 276,
                mismatch_count=1,
            )
            yield curr_match

        single_sequence_run.cancelled = True
        single_sequence_run.save()
        yield MatchingAllelePair(
            allele_1=f"B*{iterations_before_cancel + 1}:01",
            allele_2=f"B*{iterations_before_cancel + 1}:02",
            standard_bin=(
                (1,) * iterations_before_cancel
                + (2,)
                + (1,) * (269 - iterations_before_cancel)
                + (4,) * 276
            ),
            mismatch_count=1,
        )

    mock_alg_stepper = MagicMock()
    mock_hla_algorithm_instance.combine_standards_stepper.return_value = (
        mock_alg_stepper
    )
    mock_alg_stepper.__iter__.return_value = fake_stepper()

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": single_sequence_run.pk,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Iterations before the cancellation:
    for _ in range(iterations_before_cancel):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # No messages after the cancellation; the worker should then exit:
    await worker_comm.wait()

    mock_hla_algorithm_instance.get_matching_standards.assert_called_once_with(
        (1,) * 270 + (4,) * 276,
        mock_b_standards_values,
        mismatch_threshold=5,
    )

    mock_hla_algorithm_instance.combine_standards_stepper.assert_called_once_with(
        mock_hla_algorithm_instance.get_matching_standards.return_value,
        (1,) * 270 + (4,) * 276,
        0,
    )

    await ssr_interp.arefresh_from_db()
    assert ssr_interp.status == Interpretation.STOPPED
    assert ssr_interp.start_time is not None
    assert ssr_interp.end_time is not None
    assert (
        await ssr_interp.matching_allele_pairs.acount() == iterations_before_cancel + 1
    )

    # Check that all the pairs we expect are there.
    for idx in range(iterations_before_cancel + 1):
        await ssr_interp.matching_allele_pairs.aget(
            allele_1=f"B*{idx + 1}:01",
            allele_2=f"B*{idx + 1}:02",
            sequence="A" * idx + "C" + "A" * (269 - idx) + "G" * 276,
        )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "num_matches",
    [1, 2, 5],
)
async def test_no_problems(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    num_matches: int,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(
        single_sequence_run.session.pk, channel_name
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_b_standards_values = mock_hla_algorithm_stuff.standards_values["B"]

    # We define a fake "stepper" which returns the desired number of matches.
    # (Here we're assuming that num_matches should always be less than 270.)
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        curr_match: MatchingAllelePair | None = None
        for idx in range(num_matches):
            if curr_match is not None:
                # Check that the previous one was properly added:
                ssr_interp.matching_allele_pairs.get(
                    allele_1=curr_match.allele_1,
                    allele_2=curr_match.allele_2,
                    sequence=bin2nuc(curr_match.standard_bin),
                )
            curr_match = MatchingAllelePair(
                allele_1=f"B*{idx + 1}:01",
                allele_2=f"B*{idx + 1}:02",
                standard_bin=(1,) * idx + (2,) + (1,) * (269 - idx) + (4,) * 276,
                mismatch_count=1,
            )
            yield curr_match

    mock_alg_stepper = MagicMock()
    mock_hla_algorithm_instance.combine_standards_stepper.return_value = (
        mock_alg_stepper
    )
    mock_alg_stepper.__iter__.return_value = fake_stepper()

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": single_sequence_run.pk,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Iterations before the cancellation:
    for _ in range(num_matches):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # Then it finishes:
    interp_finishes_event = await channel_layer.receive(channel_name)
    assert interp_finishes_event["type"] == "websocket_controller_progress_reported"
    assert interp_finishes_event["description"] == "interpretation finished"

    # The worker should then exit:
    await worker_comm.wait()

    mock_hla_algorithm_instance.get_matching_standards.assert_called_once_with(
        (1,) * 270 + (4,) * 276,
        mock_b_standards_values,
        mismatch_threshold=5,
    )

    mock_hla_algorithm_instance.combine_standards_stepper.assert_called_once_with(
        mock_hla_algorithm_instance.get_matching_standards.return_value,
        (1,) * 270 + (4,) * 276,
        0,
    )

    await ssr_interp.arefresh_from_db()
    assert ssr_interp.status == Interpretation.COMPLETE
    assert ssr_interp.start_time is not None
    assert ssr_interp.end_time is not None
    assert await ssr_interp.matching_allele_pairs.acount() == num_matches

    # Check that all the pairs we expect are there.
    for idx in range(num_matches):
        await ssr_interp.matching_allele_pairs.aget(
            allele_1=f"B*{idx + 1}:01",
            allele_2=f"B*{idx + 1}:02",
            sequence="A" * idx + "C" + "A" * (269 - idx) + "G" * 276,
        )


# Now, some tests on batch runs.


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_batch_no_matching_standards(
    batch_run: Run,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    interp_1: Interpretation = await batch_run.interpretations.acreate(
        index=1,
        name="Dummy interpretation 1",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    interp_2: Interpretation = await batch_run.interpretations.acreate(
        index=2,
        name="Dummy interpretation 2",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="GC" * 138,
    )

    # Our script is that we start the interpretation and find no matching
    # standards.
    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_b_standards_values = mock_hla_algorithm_stuff.standards_values["B"]
    mock_hla_algorithm_instance.get_matching_standards.return_value = []

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Next, we expect (after some processing) that no matching standards were
    # found for either interpretation:
    for idx in (1, 2):
        nms_event = await channel_layer.receive(channel_name)
        assert nms_event["type"] == "websocket_controller_progress_reported"
        assert nms_event["description"] == "no matching standards found"
        assert nms_event["name"] == f"Dummy interpretation {idx}"
        assert nms_event["index"] == idx

    # The worker should then exit:
    await worker_comm.wait()

    expected_gms_calls = [
        call(
            (1,) * 270 + (4,) * 276,
            mock_b_standards_values,
            mismatch_threshold=5,
        ),
        call(
            (1, 8) * 135 + (4, 2) * 138,
            mock_b_standards_values,
            mismatch_threshold=5,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.get_matching_standards.call_args_list
        == expected_gms_calls
    )
    mock_hla_algorithm_instance.combine_standards_stepper.assert_not_called()

    for interp in (interp_1, interp_2):
        await interp.arefresh_from_db()
        assert interp.status == Interpretation.NO_MATCHING_STANDARDS
        assert interp.end_time is not None


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "iterations_before_delete",
    [0, 1, 2, 5],
)
async def test_batch_run_deleted_during_first_interpretation(
    db,
    batch_run: Run,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    iterations_before_delete: int,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    batch_run.locus = "A"
    await batch_run.asave()

    await batch_run.interpretations.acreate(
        index=1,
        name="Dummy interpretation 1",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    await batch_run.interpretations.acreate(
        index=2,
        name="Dummy interpretation 2",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="GC" * 138,
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_a_standards_values = mock_hla_algorithm_stuff.standards_values["A"]

    # Recall that mock_hla_algorithm_instance.get_matching_standards already
    # has a sensible dummy return value for testing defined.

    # A fake "stepper" for the first interpretation which will delete the run
    # after the specified number of iterations.
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        for idx in range(iterations_before_delete):
            yield MatchingAllelePair(
                allele_1=f"A*{idx + 1}:01",
                allele_2=f"A*{idx + 1}:02",
                standard_bin=(1,) * idx + (2,) + (1,) * (269 - idx) + (4,) * 276,
                mismatch_count=1,
            )
        batch_run.delete()
        yield MatchingAllelePair(
            allele_1=f"A*{iterations_before_delete + 1}:01",
            allele_2=f"A*{iterations_before_delete + 1}:02",
            standard_bin=(
                (1,) * iterations_before_delete
                + (2,)
                + (1,) * (269 - iterations_before_delete)
                + (4,) * 276
            ),
            mismatch_count=1,
        )

    mock_alg_stepper_1 = MagicMock()
    mock_alg_stepper_1.__iter__.return_value = fake_stepper()

    # combine_standards_stepper should only be called once.
    mock_hla_algorithm_instance.combine_standards_stepper.return_value = (
        mock_alg_stepper_1
    )

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Iterations before the deletion:
    for _ in range(iterations_before_delete):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # Then the deletion occurs:
    interp_dne_event = await channel_layer.receive(channel_name)
    assert interp_dne_event["type"] == "websocket_controller_progress_reported"
    assert interp_dne_event["description"] == "run disappeared"

    # The worker should then exit:
    await worker_comm.wait()

    mock_hla_algorithm_instance.get_matching_standards.assert_called_once_with(
        (1,) * 270 + (4,) * 276,
        mock_a_standards_values,
        mismatch_threshold=5,
    )

    mock_hla_algorithm_instance.combine_standards_stepper.assert_called_once_with(
        mock_hla_algorithm_instance.get_matching_standards.return_value,
        (1,) * 270 + (4,) * 276,
        0,
    )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "iterations_before_delete",
    [0, 1, 2, 5],
)
async def test_batch_run_deleted_during_second_interpretation(
    db,
    batch_run: Run,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    iterations_before_delete: int,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    batch_run.locus = "A"
    await batch_run.asave()

    await batch_run.interpretations.acreate(
        index=1,
        name="Dummy interpretation 1",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    await batch_run.interpretations.acreate(
        index=2,
        name="Dummy interpretation 2",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="GC" * 138,
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_a_standards_values = mock_hla_algorithm_stuff.standards_values["A"]

    # Recall that mock_hla_algorithm_instance.get_matching_standards already
    # has a sensible dummy return value for testing defined.

    # The first interpretation's "stepper" is routine:
    mock_alg_stepper_1 = MagicMock()
    mock_alg_stepper_1.__iter__.return_value = [
        MatchingAllelePair(
            allele_1="A*100:01",
            allele_2="A*101:02",
            standard_bin=(1,) * 100 + (2,) + (1,) * (169) + (4,) * 276,
            mismatch_count=1,
        )
    ]

    # A fake "stepper" for the second interpretation which will delete the run
    # after the specified number of iterations.
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        for idx in range(iterations_before_delete):
            yield MatchingAllelePair(
                allele_1=f"A*{idx + 1}:01",
                allele_2=f"A*{idx + 1}:02",
                standard_bin=(
                    (1, 8) * idx + (2, 8) + (1, 8) * (134 - idx) + (4, 2) * 138
                ),
                mismatch_count=1,
            )
        batch_run.delete()
        yield MatchingAllelePair(
            allele_1=f"A*{iterations_before_delete + 1}:01",
            allele_2=f"A*{iterations_before_delete + 1}:02",
            standard_bin=(
                (1, 8) * iterations_before_delete
                + (2, 8)
                + (1, 8) * (134 - iterations_before_delete)
                + (4, 2) * 138
            ),
            mismatch_count=1,
        )

    mock_alg_stepper_2 = MagicMock()
    mock_alg_stepper_2.__iter__.return_value = fake_stepper()

    # combine_standards_stepper should be called twice.
    mock_hla_algorithm_instance.combine_standards_stepper.side_effect = (
        mock_alg_stepper_1,
        mock_alg_stepper_2,
    )

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # The first interpretation finds one match and then finishes.
    match_found_event = await channel_layer.receive(channel_name)
    assert match_found_event["type"] == "websocket_controller_progress_reported"
    assert match_found_event["description"] == "matching allele pair found"
    interp_finished_event = await channel_layer.receive(channel_name)
    assert interp_finished_event["type"] == "websocket_controller_progress_reported"
    assert interp_finished_event["description"] == "interpretation finished"
    assert interp_finished_event["name"] == "Dummy interpretation 1"
    assert interp_finished_event["index"] == 1

    # In the second interpretation, iterations before the deletion:
    for _ in range(iterations_before_delete):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # Then the deletion occurs:
    interp_dne_event = await channel_layer.receive(channel_name)
    assert interp_dne_event["type"] == "websocket_controller_progress_reported"
    assert interp_dne_event["description"] == "run disappeared"

    # The worker should then exit:
    await worker_comm.wait()

    expected_gms_calls = [
        call(
            (1,) * 270 + (4,) * 276,
            mock_a_standards_values,
            mismatch_threshold=5,
        ),
        call(
            (1, 8) * 135 + (4, 2) * 138,
            mock_a_standards_values,
            mismatch_threshold=5,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.get_matching_standards.call_args_list
        == expected_gms_calls
    )

    expected_css_calls = [
        call(
            mock_hla_algorithm_instance.get_matching_standards.return_value,
            (1,) * 270 + (4,) * 276,
            0,
        ),
        call(
            mock_hla_algorithm_instance.get_matching_standards.return_value,
            (1, 8) * 135 + (4, 2) * 138,
            0,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.combine_standards_stepper.call_args_list
        == expected_css_calls
    )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "iterations_before_cancel",
    [0, 1, 2, 5],
)
@pytest.mark.parametrize(
    "locus",
    ["A", "B", "C"],
)
async def test_batch_run_cancelled_during_first_interpretation(
    db,
    batch_run: Run,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    iterations_before_cancel: int,
    locus: HLA_LOCUS,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    batch_run.locus = locus
    await batch_run.asave()

    interp_1: Interpretation = await batch_run.interpretations.acreate(
        index=1,
        name="Dummy interpretation 1",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    interp_2: Interpretation = await batch_run.interpretations.acreate(
        index=2,
        name="Dummy interpretation 2",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="GC" * 138,
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_standards_values = mock_hla_algorithm_stuff.standards_values[locus]

    # Recall that mock_hla_algorithm_instance.get_matching_standards already
    # has a sensible dummy return value for testing defined.

    # A fake "stepper" for the first interpretation which will cancel the run
    # after the specified number of iterations.
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        for idx in range(iterations_before_cancel):
            yield MatchingAllelePair(
                allele_1=f"{locus}*{idx + 1}:01",
                allele_2=f"{locus}*{idx + 1}:02",
                standard_bin=(1,) * idx + (2,) + (1,) * (269 - idx) + (4,) * 276,
                mismatch_count=1,
            )
        batch_run.cancelled = True
        batch_run.save()  # this is called in a synchronous function, not here
        yield MatchingAllelePair(
            allele_1=f"{locus}*{iterations_before_cancel + 1}:01",
            allele_2=f"{locus}*{iterations_before_cancel + 1}:02",
            standard_bin=(
                (1,) * iterations_before_cancel
                + (2,)
                + (1,) * (269 - iterations_before_cancel)
                + (4,) * 276
            ),
            mismatch_count=1,
        )

    mock_alg_stepper_1 = MagicMock()
    mock_alg_stepper_1.__iter__.return_value = fake_stepper()

    # combine_standards_stepper should only be called once.
    mock_hla_algorithm_instance.combine_standards_stepper.return_value = (
        mock_alg_stepper_1
    )

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # Iterations before the cancellation:
    for _ in range(iterations_before_cancel):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # Then the cancellation occurs and the worker should then exit:
    await worker_comm.wait()

    mock_hla_algorithm_instance.get_matching_standards.assert_called_once_with(
        (1,) * 270 + (4,) * 276,
        mock_standards_values,
        mismatch_threshold=5,
    )

    mock_hla_algorithm_instance.combine_standards_stepper.assert_called_once_with(
        mock_hla_algorithm_instance.get_matching_standards.return_value,
        (1,) * 270 + (4,) * 276,
        0,
    )

    await interp_1.arefresh_from_db()
    assert interp_1.status == Interpretation.STOPPED
    assert interp_1.start_time is not None
    assert interp_1.end_time is not None
    assert await interp_1.matching_allele_pairs.acount() == iterations_before_cancel + 1

    # Check that all the pairs we expect are there.
    for idx in range(iterations_before_cancel + 1):
        await interp_1.matching_allele_pairs.aget(
            allele_1=f"{locus}*{idx + 1}:01",
            allele_2=f"{locus}*{idx + 1}:02",
            sequence="A" * idx + "C" + "A" * (269 - idx) + "G" * 276,
        )

    await interp_2.arefresh_from_db()
    assert interp_2.status == Interpretation.STOPPED
    assert interp_2.start_time is None
    assert interp_2.end_time is None
    assert await interp_2.matching_allele_pairs.acount() == 0


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "iterations_before_cancel",
    [0, 1, 2, 5],
)
@pytest.mark.parametrize(
    "locus",
    ["A", "B", "C"],
)
async def test_batch_run_cancelled_during_second_interpretation(
    db,
    batch_run: Run,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    iterations_before_cancel: int,
    locus: HLA_LOCUS,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    batch_run.locus = locus
    await batch_run.asave()

    interp_1: Interpretation = await batch_run.interpretations.acreate(
        index=1,
        name="Dummy interpretation 1",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    interp_2: Interpretation = await batch_run.interpretations.acreate(
        index=2,
        name="Dummy interpretation 2",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="GC" * 138,
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_standards_values = mock_hla_algorithm_stuff.standards_values[locus]

    # Recall that mock_hla_algorithm_instance.get_matching_standards already
    # has a sensible dummy return value for testing defined.

    # The first interpretation's "stepper" is routine:
    mock_alg_stepper_1 = MagicMock()
    mock_alg_stepper_1.__iter__.return_value = [
        MatchingAllelePair(
            allele_1=f"{locus}*100:01",
            allele_2=f"{locus}*101:02",
            standard_bin=(1,) * 100 + (2,) + (1,) * (169) + (4,) * 276,
            mismatch_count=1,
        )
    ]

    # A fake "stepper" for the second interpretation which will cancel the run
    # after the specified number of iterations.
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        for idx in range(iterations_before_cancel):
            yield MatchingAllelePair(
                allele_1=f"{locus}*{idx + 1}:01",
                allele_2=f"{locus}*{idx + 1}:02",
                standard_bin=(
                    (1, 8) * idx + (2, 8) + (1, 8) * (134 - idx) + (4, 2) * 138
                ),
                mismatch_count=1,
            )
        batch_run.cancelled = True
        batch_run.save()  # this is called in a synchronous function, not here
        yield MatchingAllelePair(
            allele_1=f"{locus}*{iterations_before_cancel + 1}:01",
            allele_2=f"{locus}*{iterations_before_cancel + 1}:02",
            standard_bin=(
                (1, 8) * iterations_before_cancel
                + (2, 8)
                + (1, 8) * (134 - iterations_before_cancel)
                + (4, 2) * 138
            ),
            mismatch_count=1,
        )

    mock_alg_stepper_2 = MagicMock()
    mock_alg_stepper_2.__iter__.return_value = fake_stepper()

    # combine_standards_stepper will be called twice:
    mock_hla_algorithm_instance.combine_standards_stepper.side_effect = (
        mock_alg_stepper_1,
        mock_alg_stepper_2,
    )

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # The first interpretation finds one match and then finishes.
    match_found_event = await channel_layer.receive(channel_name)
    assert match_found_event["type"] == "websocket_controller_progress_reported"
    assert match_found_event["description"] == "matching allele pair found"
    interp_finished_event = await channel_layer.receive(channel_name)
    assert interp_finished_event["type"] == "websocket_controller_progress_reported"
    assert interp_finished_event["description"] == "interpretation finished"
    assert interp_finished_event["name"] == "Dummy interpretation 1"
    assert interp_finished_event["index"] == 1

    # Iterations before the cancellation:
    for _ in range(iterations_before_cancel):
        match_found_event = await channel_layer.receive(channel_name)
        assert match_found_event["type"] == "websocket_controller_progress_reported"
        assert match_found_event["description"] == "matching allele pair found"

    # Then the cancellation occurs and the worker should then exit:
    await worker_comm.wait()

    expected_gms_calls = [
        call(
            (1,) * 270 + (4,) * 276,
            mock_standards_values,
            mismatch_threshold=5,
        ),
        call(
            (1, 8) * 135 + (4, 2) * 138,
            mock_standards_values,
            mismatch_threshold=5,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.get_matching_standards.call_args_list
        == expected_gms_calls
    )

    expected_css_calls = [
        call(
            mock_hla_algorithm_instance.get_matching_standards.return_value,
            (1,) * 270 + (4,) * 276,
            0,
        ),
        call(
            mock_hla_algorithm_instance.get_matching_standards.return_value,
            (1, 8) * 135 + (4, 2) * 138,
            0,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.combine_standards_stepper.call_args_list
        == expected_css_calls
    )

    # The first interpretation completed without issue:
    await interp_1.arefresh_from_db()
    assert interp_1.status == Interpretation.COMPLETE
    assert interp_1.start_time is not None
    assert interp_1.end_time is not None
    assert await interp_1.matching_allele_pairs.acount() == 1
    await interp_1.matching_allele_pairs.aget(
        allele_1=f"{locus}*100:01",
        allele_2=f"{locus}*101:02",
        sequence="A" * 100 + "C" + "A" * (169) + "G" * 276,
    )

    # The second was stopped:
    await interp_2.arefresh_from_db()
    assert interp_2.status == Interpretation.STOPPED
    assert interp_2.start_time is not None
    assert interp_2.end_time is not None
    assert await interp_2.matching_allele_pairs.acount() == iterations_before_cancel + 1
    # Check that all the pairs we expect are there.
    for idx in range(iterations_before_cancel + 1):
        await interp_2.matching_allele_pairs.aget(
            allele_1=f"{locus}*{idx + 1}:01",
            allele_2=f"{locus}*{idx + 1}:02",
            sequence="AT" * idx + "CT" + "AT" * (134 - idx) + "GC" * 138,
        )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "locus",
    ["A", "B", "C"],
)
async def test_batch_run_no_problems(
    db,
    batch_run: Run,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    locus: HLA_LOCUS,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    batch_run.locus = locus
    await batch_run.asave()

    interp_1: Interpretation = await batch_run.interpretations.acreate(
        index=1,
        name="Dummy interpretation 1",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    interp_2: Interpretation = await batch_run.interpretations.acreate(
        index=2,
        name="Dummy interpretation 2",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="GC" * 138,
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_standards_values = mock_hla_algorithm_stuff.standards_values[locus]

    # Recall that mock_hla_algorithm_instance.get_matching_standards already
    # has a sensible dummy return value for testing defined.

    # The first interpretation finds one match:
    mock_alg_stepper_1 = MagicMock()
    mock_alg_stepper_1.__iter__.return_value = [
        MatchingAllelePair(
            allele_1=f"{locus}*100:01",
            allele_2=f"{locus}*101:02",
            standard_bin=(1,) * 100 + (2,) + (1,) * (169) + (4,) * 276,
            mismatch_count=1,
        )
    ]

    # The second interpretation finds two matches:
    mock_alg_stepper_2 = MagicMock()
    mock_alg_stepper_2.__iter__.return_value = [
        MatchingAllelePair(
            allele_1=f"{locus}*01:01",
            allele_2=f"{locus}*02:02",
            standard_bin=(1, 8) * 100 + (2, 8) + (1, 8) * (34) + (4, 2) * 138,
            mismatch_count=1,
        ),
        MatchingAllelePair(
            allele_1=f"{locus}*03:01",
            allele_2=f"{locus}*04:02",
            standard_bin=(1, 8) * 50 + (2, 8) + (1, 8) * (84) + (4, 2) * 138,
            mismatch_count=1,
        ),
    ]

    # combine_standards_stepper will be called twice:
    mock_hla_algorithm_instance.combine_standards_stepper.side_effect = (
        mock_alg_stepper_1,
        mock_alg_stepper_2,
    )

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # The first interpretation finds one match and then finishes.
    match_found_event = await channel_layer.receive(channel_name)
    assert match_found_event["type"] == "websocket_controller_progress_reported"
    assert match_found_event["description"] == "matching allele pair found"
    interp1_finished_event = await channel_layer.receive(channel_name)
    assert interp1_finished_event["type"] == "websocket_controller_progress_reported"
    assert interp1_finished_event["description"] == "interpretation finished"
    assert interp1_finished_event["name"] == "Dummy interpretation 1"
    assert interp1_finished_event["index"] == 1

    match1_found_event = await channel_layer.receive(channel_name)
    assert match1_found_event["type"] == "websocket_controller_progress_reported"
    assert match1_found_event["description"] == "matching allele pair found"
    match2_found_event = await channel_layer.receive(channel_name)
    assert match2_found_event["type"] == "websocket_controller_progress_reported"
    assert match2_found_event["description"] == "matching allele pair found"
    interp2_finished_event = await channel_layer.receive(channel_name)
    assert interp2_finished_event["type"] == "websocket_controller_progress_reported"
    assert interp2_finished_event["description"] == "interpretation finished"
    assert interp2_finished_event["name"] == "Dummy interpretation 2"
    assert interp2_finished_event["index"] == 2

    # Then the cancellation occurs and the worker should then exit:
    await worker_comm.wait()

    expected_gms_calls = [
        call(
            (1,) * 270 + (4,) * 276,
            mock_standards_values,
            mismatch_threshold=5,
        ),
        call(
            (1, 8) * 135 + (4, 2) * 138,
            mock_standards_values,
            mismatch_threshold=5,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.get_matching_standards.call_args_list
        == expected_gms_calls
    )

    expected_css_calls = [
        call(
            mock_hla_algorithm_instance.get_matching_standards.return_value,
            (1,) * 270 + (4,) * 276,
            0,
        ),
        call(
            mock_hla_algorithm_instance.get_matching_standards.return_value,
            (1, 8) * 135 + (4, 2) * 138,
            0,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.combine_standards_stepper.call_args_list
        == expected_css_calls
    )

    # The first interpretation completed without issue:
    await interp_1.arefresh_from_db()
    assert interp_1.status == Interpretation.COMPLETE
    assert interp_1.start_time is not None
    assert interp_1.end_time is not None
    assert await interp_1.matching_allele_pairs.acount() == 1
    await interp_1.matching_allele_pairs.aget(
        allele_1=f"{locus}*100:01",
        allele_2=f"{locus}*101:02",
        sequence="A" * 100 + "C" + "A" * (169) + "G" * 276,
    )

    # The second also completed without issue:
    await interp_2.arefresh_from_db()
    assert interp_2.status == Interpretation.COMPLETE
    assert interp_2.start_time is not None
    assert interp_2.end_time is not None
    assert await interp_2.matching_allele_pairs.acount() == 2
    # Check that all the pairs we expect are there.
    await interp_2.matching_allele_pairs.aget(
        allele_1=f"{locus}*01:01",
        allele_2=f"{locus}*02:02",
        sequence="AT" * 100 + "CT" + "AT" * 34 + "GC" * 138,
    )
    await interp_2.matching_allele_pairs.aget(
        allele_1=f"{locus}*03:01",
        allele_2=f"{locus}*04:02",
        sequence="AT" * 50 + "CT" + "AT" * 84 + "GC" * 138,
    )


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
@pytest.mark.parametrize(
    "locus",
    ["A", "B", "C"],
)
async def test_batch_run_typical_case(
    db,
    batch_run: Run,
    mock_hla_algorithm_stuff: MockHLAStuff,
    worker_comm: ApplicationCommunicator,
    locus: HLA_LOCUS,
):
    channel_name: str = "testing_channel"
    channel_layer = await prepared_channel_layer(batch_run.session.pk, channel_name)

    batch_run.locus = locus
    await batch_run.asave()

    interp_1: Interpretation = await batch_run.interpretations.acreate(
        index=1,
        name="Dummy interpretation 1",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="G" * 276,
    )
    interp_2: Interpretation = await batch_run.interpretations.acreate(
        index=2,
        name="Dummy interpretation 2",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="GC" * 138,
    )
    interp_3: Interpretation = await batch_run.interpretations.acreate(
        index=3,
        name="Dummy interpretation 3",
        status=Interpretation.PENDING,
        exon2="A" * 270,
        exon3="GC" * 138,
    )
    interp_4: Interpretation = await batch_run.interpretations.acreate(
        index=4,
        name="Dummy interpretation 4",
        status=Interpretation.PENDING,
        exon2="AT" * 135,
        exon3="G" * 276,
    )

    mock_hla_algorithm_instance = mock_hla_algorithm_stuff.instance
    mock_standards_values = mock_hla_algorithm_stuff.standards_values[locus]

    # The first call will have no matching standards; the second and third
    # will work normally.  The run will be cancelled so there will be no fourth
    # call.
    gms_2 = MagicMock()
    gms_3 = MagicMock()
    mock_hla_algorithm_instance.get_matching_standards.side_effect = [
        [],
        [gms_2],
        [gms_3],
    ]

    # The first interpretation ends with "no matching standards".  The second
    # finds one match:
    mock_alg_stepper_2 = MagicMock()
    mock_alg_stepper_2.__iter__.return_value = [
        MatchingAllelePair(
            allele_1=f"{locus}*100:01",
            allele_2=f"{locus}*101:02",
            standard_bin=(1,) * 100 + (2,) + (1,) * (169) + (4,) * 276,
            mismatch_count=1,
        )
    ]

    # The second interpretation finds two matches before being cancelled:
    def fake_stepper() -> Generator[MatchingAllelePair, None, None]:
        for idx in range(2):
            yield MatchingAllelePair(
                allele_1=f"{locus}*{idx + 1}:01",
                allele_2=f"{locus}*{idx + 1}:02",
                standard_bin=(
                    (1, 8) * idx + (2, 8) + (1, 8) * (134 - idx) + (4, 2) * 138
                ),
                mismatch_count=1,
            )
        batch_run.cancelled = True
        batch_run.save()
        yield MatchingAllelePair(
            allele_1=f"{locus}*03:01",
            allele_2=f"{locus}*03:02",
            standard_bin=((1, 8) * 2 + (2, 8) + (1, 8) * (132) + (4, 2) * 138),
            mismatch_count=1,
        )

    mock_alg_stepper_3 = MagicMock()
    mock_alg_stepper_3.__iter__.return_value = fake_stepper()

    # combine_standards_stepper will be called twice (since the fourth
    # interpretation won't happen at all):
    mock_hla_algorithm_instance.combine_standards_stepper.side_effect = (
        mock_alg_stepper_2,
        mock_alg_stepper_3,
    )

    # Kick off the run:
    await worker_comm.send_input(
        {
            "type": "worker_process_run",
            "run_id": batch_run.id,
        }
    )

    # First, we expect an acknowledgement that the run started:
    start_event = await channel_layer.receive(channel_name)
    assert start_event["type"] == "websocket_controller_worker_started_run"

    # The first interpretation finishes with no matching standards found.
    nms_event = await channel_layer.receive(channel_name)
    assert nms_event["type"] == "websocket_controller_progress_reported"
    assert nms_event["description"] == "no matching standards found"
    assert nms_event["name"] == "Dummy interpretation 1"
    assert nms_event["index"] == 1

    # The second interpretation finds one match and then finishes.
    match_found_event = await channel_layer.receive(channel_name)
    assert match_found_event["type"] == "websocket_controller_progress_reported"
    assert match_found_event["description"] == "matching allele pair found"
    interp2_finished_event = await channel_layer.receive(channel_name)
    assert interp2_finished_event["type"] == "websocket_controller_progress_reported"
    assert interp2_finished_event["description"] == "interpretation finished"
    assert interp2_finished_event["name"] == "Dummy interpretation 2"
    assert interp2_finished_event["index"] == 2

    # The third interpretation finds two matches before the run is cancelled.
    match1_found_event = await channel_layer.receive(channel_name)
    assert match1_found_event["type"] == "websocket_controller_progress_reported"
    assert match1_found_event["description"] == "matching allele pair found"
    match2_found_event = await channel_layer.receive(channel_name)
    assert match2_found_event["type"] == "websocket_controller_progress_reported"
    assert match2_found_event["description"] == "matching allele pair found"

    # Then the cancellation occurs and the worker should then exit:
    await worker_comm.wait()

    expected_gms_calls = [
        call(
            (1,) * 270 + (4,) * 276,
            mock_standards_values,
            mismatch_threshold=5,
        ),
        call(
            (1, 8) * 135 + (4, 2) * 138,
            mock_standards_values,
            mismatch_threshold=5,
        ),
        call(
            (1,) * 270 + (4, 2) * 138,
            mock_standards_values,
            mismatch_threshold=5,
        ),
    ]
    assert (
        mock_hla_algorithm_instance.get_matching_standards.call_args_list
        == expected_gms_calls
    )

    expected_css_calls = [
        call([gms_2], (1, 8) * 135 + (4, 2) * 138, 0),
        call([gms_3], (1,) * 270 + (4, 2) * 138, 0),
    ]
    assert (
        mock_hla_algorithm_instance.combine_standards_stepper.call_args_list
        == expected_css_calls
    )

    # The first interpretation completed with no matching standards:
    await interp_1.arefresh_from_db()
    assert interp_1.status == Interpretation.NO_MATCHING_STANDARDS
    assert interp_1.start_time is not None
    assert interp_1.end_time is not None
    assert await interp_1.matching_allele_pairs.acount() == 0

    # The second completed without issue:
    await interp_2.arefresh_from_db()
    assert interp_2.status == Interpretation.COMPLETE
    assert interp_2.start_time is not None
    assert interp_2.end_time is not None
    assert await interp_2.matching_allele_pairs.acount() == 1
    await interp_2.matching_allele_pairs.aget(
        allele_1=f"{locus}*100:01",
        allele_2=f"{locus}*101:02",
        sequence="A" * 100 + "C" + "A" * (169) + "G" * 276,
    )

    # The third got 2 matches before cancellation (and a third "during" the
    # cancellation):
    await interp_3.arefresh_from_db()
    assert interp_3.status == Interpretation.STOPPED
    assert interp_3.start_time is not None
    assert interp_3.end_time is not None
    assert await interp_3.matching_allele_pairs.acount() == 3
    # Check that all the pairs we expect are there.
    await interp_3.matching_allele_pairs.aget(
        allele_1=f"{locus}*1:01",
        allele_2=f"{locus}*1:02",
        sequence="CT" + "AT" * 134 + "GC" * 138,
    )
    await interp_3.matching_allele_pairs.aget(
        allele_1=f"{locus}*2:01",
        allele_2=f"{locus}*2:02",
        sequence="ATCT" + "AT" * 133 + "GC" * 138,
    )
    await interp_3.matching_allele_pairs.aget(
        allele_1=f"{locus}*03:01",
        allele_2=f"{locus}*03:02",
        sequence="ATATCT" + "AT" * 132 + "GC" * 138,
    )

    # The fourth didn't occur at all.
    await interp_4.arefresh_from_db()
    assert interp_4.status == Interpretation.STOPPED
    assert interp_4.start_time is None
    assert interp_4.end_time is None
    assert await interp_4.matching_allele_pairs.acount() == 0
