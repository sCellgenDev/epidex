"""assets/tmpdir.sh: which TMPDIR a task gets, and why it falls back."""
import os
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "assets" / "tmpdir.sh"


def choose(work, attempt=1, need=0, tmp_dir="", visible="*", env_tmpdir=None):
    """Source the script in `work` (the task directory); TMPDIR and the log."""
    env = {k: v for k, v in os.environ.items() if k != "TMPDIR"}
    if env_tmpdir:
        env["TMPDIR"] = str(env_tmpdir)
    result = subprocess.run(
        ["bash", "-euc", '. "$0" "$@"; echo "$TMPDIR"', str(SCRIPT),
         str(attempt), str(need), str(tmp_dir), visible],
        cwd=work, env=env, capture_output=True, text=True, check=True)
    return result.stdout.strip(), result.stderr


def root(path):
    return "/" + Path(path).resolve().parts[1]


@pytest.fixture
def dirs(tmp_path):
    work, scratch = tmp_path / "work", tmp_path / "scratch"
    work.mkdir()
    return work, scratch


def test_first_choice_is_used(dirs):
    work, scratch = dirs
    assert choose(work, tmp_dir=scratch) == (str(scratch), "")
    assert scratch.is_dir()                                  # created
    assert choose(work, env_tmpdir=scratch)[0] == str(scratch)   # $TMPDIR when unset
    assert choose(work, tmp_dir=scratch, visible=f"/x {root(scratch)}")[0] == str(scratch)


def test_every_retry_uses_the_work_directory(dirs):
    work, scratch = dirs
    tmp, log = choose(work, attempt=2, tmp_dir=scratch)
    assert tmp == str(work / ".tmp") and (work / ".tmp").is_dir()
    assert "attempt 2" in log


def test_unwritable_or_invisible_falls_back(dirs):
    work, scratch = dirs
    tmp, log = choose(work, tmp_dir="/proc/epidex-not-here")
    assert tmp == str(work / ".tmp") and "not writable" in log
    tmp, log = choose(work, tmp_dir=scratch, visible="/somewhere-else")
    assert tmp == str(work / ".tmp")
    assert "not visible inside the container" in log and root(scratch) in log
    assert choose(work, tmp_dir=scratch, visible="")[0] == str(work / ".tmp")   # docker, no tmp_dir


def test_space_is_checked_only_for_tasks_that_need_it(dirs):
    work, scratch = dirs
    tmp, log = choose(work, need=10**18, tmp_dir=scratch)
    assert tmp == str(work / ".tmp") and "MB free and the task needs about" in log
    assert choose(work, need=1024, tmp_dir=scratch)[0] == str(scratch)
    assert choose(work, need=0, tmp_dir=scratch)[0] == str(scratch)


@pytest.mark.skipif(not Path("/dev/shm").is_dir(), reason="no /dev/shm")
def test_memory_backed_tmp_is_avoided_for_large_temp(dirs):
    work, _ = dirs
    fstype = subprocess.run(["stat", "-f", "-c", "%T", "/dev/shm"],
                            capture_output=True, text=True).stdout.strip()
    if fstype != "tmpfs":
        pytest.skip("/dev/shm is not a tmpfs here")
    tmp, log = choose(work, need=1024, tmp_dir="/dev/shm")
    assert tmp == str(work / ".tmp") and "tmpfs" in log
    assert choose(work, need=0, tmp_dir="/dev/shm")[0] == "/dev/shm"
