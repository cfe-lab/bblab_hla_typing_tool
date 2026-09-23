from collections.abc import Generator
from dataclasses import dataclass
from unittest.mock import MagicMock, call

import pytest
from channels.layers import get_channel_layer
from channels.testing import ApplicationCommunicator
from django.contrib.sessions.models import Session
from hla_algorithm.models import MatchingAllelePair
from hla_algorithm.utils import HLA_LOCUS, bin2nuc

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
def single_sequence_run(db, session_store, hla_allele_list: HLAAlleleList) -> Run:
    session = Session.objects.get(pk=session_store.session_key)
    run = Run(
        session=session,
        mode="single sequence",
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

    mock_standards_values = {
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
async def test_hla_tool_worker_consumer_no_matching_standards(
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
async def test_hla_tool_worker_consumer_interpretation_deleted(
    db,
    single_sequence_run: Run,
    ssr_interp: Interpretation,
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
    assert interp_dne_event["type"] == "run_disappeared"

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
    "iterations_before_cancel",
    [0, 1, 2, 5],
)
async def test_hla_tool_worker_consumer_run_cancelled(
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
async def test_hla_tool_worker_consumer_no_problems(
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
@pytest.fixture
def batch_run(db, session_store, hla_allele_list: HLAAlleleList) -> Run:
    session = Session.objects.get(pk=session_store.session_key)
    run = Run(
        session=session,
        mode="batch",
        locus="B",
        hla_allele_list=hla_allele_list,
    )
    run.save()
    return run


@pytest.mark.asyncio
@pytest.mark.django_db(transaction=True)
async def test_hla_tool_worker_consumer_batch_no_matching_standards(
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
async def test_hla_tool_worker_consumer_batch_run_deleted_during_first_interpretation(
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
    assert interp_dne_event["type"] == "run_disappeared"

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
async def test_hla_tool_worker_consumer_batch_run_deleted_during_second_interpretation(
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
    assert interp_dne_event["type"] == "run_disappeared"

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
async def test_hla_tool_worker_consumer_batch_run_cancelled_during_first_interpretation(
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

    # FIXME we gotta check the interpretations and stuff
