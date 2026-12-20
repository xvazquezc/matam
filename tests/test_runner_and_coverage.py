import logging
import sys
import time
from pathlib import Path

import pytest

SCRIPTS_DIR = Path(__file__).parent.parent / 'scripts'
sys.path.insert(0, str(SCRIPTS_DIR))
import runner  # noqa: E402
import sample_sam_by_coverage  # noqa: E402
sys.path.pop(0)


def test_pipeline_failure_is_masked_only_when_pipefail_is_disabled():
    # Documents the plain /bin/sh behaviour that pipefail exists to avoid.
    assert runner.logged_call('false | true', pipefail=False) == 0


def test_pipefail_is_the_default_and_reports_a_failure_anywhere_in_the_pipeline():
    assert runner.logged_call('false | true') != 0
    assert runner.logged_call('gzip -cd /nonexistent.gz | wc -l') != 0
    assert runner.logged_call('true | true') == 0


def test_check_call_exits_on_a_failure_inside_a_pipeline():
    with pytest.raises(SystemExit):
        runner.logged_check_call('false | cat')


def test_check_call_exits_with_the_commands_status():
    with pytest.raises(SystemExit) as error:
        runner.logged_check_call('exit 3')
    assert error.value.code == 3


@pytest.mark.parametrize('command', [
    "sh -c 'kill -9 $$'",   # the command killed (as by the OOM killer): bash gives 137
    'kill -9 $$',           # the shell itself killed: Popen gives -9
])
def test_a_killed_command_exits_137_so_it_can_be_retried_with_more_memory(command):
    with pytest.raises(SystemExit) as error:
        runner.logged_check_call(command)
    assert error.value.code == 137


def test_exit_status_of_a_signal():
    assert runner.exit_status(-9) == 137
    assert runner.exit_status(-15) == 143
    assert runner.exit_status(2) == 2


def test_command_failed_keeps_its_status_across_processes():
    import pickle
    failed = pickle.loads(pickle.dumps(runner.CommandFailed(137)))
    assert isinstance(failed, Exception) and not isinstance(failed, SystemExit)
    assert failed.status == 137


class SlowFirstHandler(logging.Handler):
    """Collects messages; the first one is slow, as a busy log handler can be."""

    def __init__(self):
        super().__init__(logging.INFO)
        self.messages = []

    def emit(self, record):
        if not self.messages:
            time.sleep(0.5)
        self.messages.append(record.getMessage())


def test_verbose_output_is_logged_to_the_end():
    # The output used to be read only while the process was running: output
    # written while the first chunk was being logged, by a process that then
    # exited, was lost.
    handler = SlowFirstHandler()
    root = logging.getLogger()
    old_level = root.level
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    try:
        command = 'printf start; sleep 0.1; printf " END-é"'
        assert runner.logged_call(command, verbose=True) == 0
    finally:
        root.removeHandler(handler)
        root.setLevel(old_level)
    assert ''.join(handler.messages) == 'start END-é'


def test_reference_coverage_counts_each_aligned_reference_position():
    # Two reads on a 10 bp reference: 1-based POS 1 with 4M, POS 3 with 2M1D2M.
    alignments = [['r1', '0', 'ref', '1', '255', '4M'],
                  ['r2', '0', 'ref', '3', '255', '2M1D2M']]

    coverage = sample_sam_by_coverage.compute_ref_coverage(alignments, 10)

    assert coverage.tolist() == [1, 1, 2, 2, 1, 1, 1, 0, 0, 0]
