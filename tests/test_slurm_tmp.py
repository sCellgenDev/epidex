"""bin/epidex/slurm_tmp.py: finding how a cluster requests temporary disk."""
import pytest

from epidex import slurm_tmp


def test_parse_gres_keeps_disk_like_entries():
    field = ("gpu:nvidia_h100_nvl:4(S:0-15),shard:nvidia_h100_nvl:48(S:0-15),"
             "tmpspace:1800G,nvme:2")
    assert slurm_tmp.parse_gres(field) == {"tmpspace": (1800 << 30, True), "nvme": (2, False)}
    assert slurm_tmp.parse_gres("(null)") == {}


def test_candidates_in_order_with_the_largest_node():
    rows = [("tmpspace:900G", "0"), ("tmpspace:1800G,gpu:a100:4", "0"), ("(null)", "200000")]
    assert slurm_tmp.candidates(rows) == [
        ("--gres=tmpspace:{size}", 1800 << 30, "--gres=tmpspace:10G"),
        ("--tmp={size}", 200000 << 20, "--tmp=10G")]
    assert slurm_tmp.candidates([("gpu:a100:4", "0")]) == []
    assert slurm_tmp.candidates([("nvme:3500", "0")]) == [
        ("--gres=nvme:{gb}", 3500 << 30, "--gres=nvme:10")]


@pytest.fixture
def cluster(monkeypatch):
    """A fake cluster: its sinfo rows, and the options sbatch --test-only accepts."""
    state = {"rows": [], "accepts": set(), "tried": []}
    monkeypatch.setattr(slurm_tmp.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(slurm_tmp, "_sinfo_rows", lambda partition: state["rows"])

    def accepted(option, partition):
        state["tried"].append(option)
        return option in state["accepts"]
    monkeypatch.setattr(slurm_tmp, "_accepted", accepted)
    return state


def test_detect_uses_the_first_form_slurm_accepts(cluster):
    cluster["rows"] = [("tmpspace:2000G", "100000")]
    cluster["accepts"] = {"--tmp=10G"}          # the GRES is advertised but refused
    found = slurm_tmp.detect("long")
    assert found.request == "--tmp={size}"
    assert found.ceiling == f"{int((100000 << 20) * 0.9) >> 30}G"
    assert cluster["tried"] == ["--gres=tmpspace:10G", "--tmp=10G"]
    assert "partition long accepts --tmp={size}" in found.reason

    cluster["accepts"] = {"--gres=tmpspace:10G"}
    assert slurm_tmp.detect().request == "--gres=tmpspace:{size}"


def test_detect_requests_nothing_when_nothing_is_offered(cluster):
    cluster["rows"] = [("gpu:l40s:4", "0"), ("(null)", "0")]
    found = slurm_tmp.detect()
    assert found.request is None and found.ceiling is None
    assert "offers no per-job request" in found.reason and cluster["tried"] == []


def test_detect_without_slurm(monkeypatch):
    monkeypatch.setattr(slurm_tmp.shutil, "which", lambda name: None)
    assert slurm_tmp.detect().request is None
