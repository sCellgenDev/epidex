"""assets/tmpdir.sh: which temporary directory a task gets, and why."""
import os
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "assets" / "tmpdir.sh"
# The variables the script reads; cleared so the host running the tests (a
# Slurm job, say) does not decide the answer.
JOB_VARS = ("TMPDIR", "TMP", "TEMP", "LOCAL_SCRATCH", "LOCALSCRATCH", "SLURM_TMPDIR",
            "SLURM_JOB_ID", "PBS_JOBID", "LSB_JOBID", "JOB_ID")
FAKE_FALLOCATE = """#!/bin/sh
# fallocate -l BYTES FILE, refused under $FAKE_DIR above $FAKE_LIMIT bytes
case "$3" in
    "$FAKE_DIR"/*) [ "$2" -le "${FAKE_LIMIT:-0}" ] || { echo "fallocate: fallocate failed: $FAKE_MSG" >&2; exit 1; } ;;
esac
: > "$3"
"""


def choose(work, attempt=1, need=0, tmp_dir="", env=None, path_prefix=None):
    """Source the script in `work` (the task directory): (directory, log)."""
    full = {k: v for k, v in os.environ.items() if k not in JOB_VARS}
    full.update({k: str(v) for k, v in (env or {}).items()})
    if path_prefix:
        full["PATH"] = f"{path_prefix}:{full['PATH']}"
    result = subprocess.run(
        ["bash", "-euc", '. "$0" "$@"; [ "$TMPDIR" = "$EPIDEX_TMP_HOST" ]; echo "$TMPDIR"',
         str(SCRIPT), str(attempt), str(need), str(tmp_dir)],
        cwd=work, env=full, capture_output=True, text=True, check=True)
    return Path(result.stdout.strip()), result.stderr


@pytest.fixture
def dirs(tmp_path):
    work, scratch, other = tmp_path / "work", tmp_path / "scratch", tmp_path / "other"
    for d in (work, scratch, other):
        d.mkdir()
    return work, scratch, other


@pytest.fixture
def fake_fallocate(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "fallocate").write_text(FAKE_FALLOCATE)
    (bin_dir / "fallocate").chmod(0o755)
    return bin_dir


def test_a_private_directory_in_the_first_place_that_fits(dirs):
    work, scratch, other = dirs
    tmp, log = choose(work, tmp_dir=scratch, env={"TMPDIR": other})
    assert tmp.parent == scratch and tmp.name.startswith("epidex.") and tmp.is_dir()
    assert f"temporary files in {tmp}" in log
    assert choose(work, env={"TMPDIR": other})[0].parent == other
    # tmp_dir is created when missing; a job's own directories are not
    assert choose(work, tmp_dir=scratch / "new")[0].parent == scratch / "new"


def test_the_schedulers_directory_comes_before_tmpdir(dirs):
    work, scratch, other = dirs
    tmp, _ = choose(work, env={"SLURM_TMPDIR": scratch, "TMPDIR": other})
    assert tmp.parent == scratch


def test_an_inherited_tmpdir_from_another_node_is_passed_over(dirs):
    work, _, other = dirs
    tmp, log = choose(work, env={"TMPDIR": "/scratch/999999999", "TMP": other})
    assert tmp.parent == other and "999999999" not in log


def test_a_quota_df_cannot_see_is_found_by_reserving_the_space(dirs, fake_fallocate):
    work, scratch, other = dirs
    env = {"TMPDIR": scratch, "TMP": other, "FAKE_DIR": scratch, "FAKE_LIMIT": 100 << 20,
           "FAKE_MSG": "Disk quota exceeded"}
    tmp, log = choose(work, env=env, path_prefix=fake_fallocate)
    assert tmp.parent == other
    assert f"not in {scratch}: 512 MB is over the user's quota" in log
    # the log must not read like the task's own failure (errorStrategy greps it)
    assert "disk quota exceeded" not in log.lower()
    assert not list(scratch.iterdir())                   # the probe file is gone


def test_each_retry_reserves_twice_as_much(dirs, fake_fallocate):
    work, scratch, other = dirs
    env = {"TMPDIR": scratch, "TMP": other, "FAKE_DIR": scratch, "FAKE_LIMIT": 3 << 30,
           "FAKE_MSG": "No space left on device"}
    assert choose(work, need=2 << 30, env=env, path_prefix=fake_fallocate)[0].parent == scratch
    tmp, log = choose(work, attempt=2, need=2 << 30, env=env, path_prefix=fake_fallocate)
    assert tmp.parent == other and "cannot reserve 4096 MB" in log


def test_the_work_directory_only_when_nothing_fits(dirs):
    work, scratch, _ = dirs
    tmp, log = choose(work, need=10**18, tmp_dir=scratch)
    assert tmp == work / ".tmp" and tmp.is_dir()
    assert "WARNING: no local disk" in log and "MB free" in log


@pytest.mark.skipif(not Path("/dev/shm").is_dir(), reason="no /dev/shm")
def test_memory_backed_tmp_only_for_tasks_that_write_little(dirs):
    work, _, other = dirs
    fstype = subprocess.run(["stat", "-f", "-c", "%T", "/dev/shm"],
                            capture_output=True, text=True).stdout.strip()
    if fstype != "tmpfs":
        pytest.skip("/dev/shm is not a tmpfs here")
    tmp, log = choose(work, need=1024, env={"TMPDIR": "/dev/shm", "TMP": other})
    assert tmp.parent == other and "in memory (tmpfs)" in log
    tmp, _ = choose(work, need=0, env={"TMPDIR": "/dev/shm"})
    assert tmp.parent == Path("/dev/shm")
    tmp.rmdir()
