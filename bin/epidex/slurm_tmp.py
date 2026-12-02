"""How this Slurm cluster lets a job ask for local temporary disk.

Clusters differ: some offer a generic resource (``--gres=tmpspace:20G``,
``--gres=nvme:20``), some Slurm's own ``--tmp=20G``, many nothing at all, and a
request a cluster does not offer makes every job unschedulable. So nothing is
assumed. The candidates are read from what the nodes of the partition
advertise (``sinfo``: their generic resources and TmpDisk), and each is tried
with ``sbatch --test-only``, which validates a request against the cluster
without submitting anything. The first one Slurm accepts is used; the ceiling
is 90 % of the most any node advertises.
"""
from __future__ import annotations

import re
import shutil
import subprocess
from dataclasses import dataclass

#: Generic resources that are disk space, by name.
_DISK_NAME = re.compile(r"tmp|scratch|disk|ssd|nvme|local", re.IGNORECASE)
_UNITS = {"": 1, "K": 1 << 10, "M": 1 << 20, "G": 1 << 30, "T": 1 << 40, "P": 1 << 50}
#: The size each candidate is tried with: large enough that a GRES counting
#: devices (nvme:2) rather than gigabytes is refused, as it should be.
_PROBE_GB = 10


@dataclass
class TmpRequest:
    request: str | None     # e.g. '--gres=tmpspace:{size}'; None: nothing to ask for
    ceiling: str | None     # e.g. '1620G'
    reason: str             # one line for the run's notes


def parse_gres(field: str) -> dict[str, tuple[int, bool]]:
    """``sinfo %G`` -> {name: (count, has_unit)}, the disk-like entries only.

    An entry is ``name[:type]:count[(S:...)]``; count may carry a unit (1800G).
    """
    found: dict[str, tuple[int, bool]] = {}
    for entry in re.sub(r"\([^)]*\)", "", field or "").split(","):
        parts = entry.strip().split(":")
        if not parts[0] or parts[0] == "(null)" or not _DISK_NAME.search(parts[0]):
            continue
        m = re.fullmatch(r"(\d+)([KMGTP]?)", parts[-1] if len(parts) > 1 else "1", re.IGNORECASE)
        if m:
            unit = m.group(2).upper()
            found[parts[0]] = (int(m.group(1)) * _UNITS[unit], bool(unit))
    return found


def candidates(rows: list[tuple[str, str]]) -> list[tuple[str, int, str]]:
    """(gres, tmp_disk_mb) per node -> [(request form, ceiling bytes, probe option)]."""
    gres: dict[str, tuple[int, bool]] = {}
    tmp_disk = 0
    for gres_field, disk_field in rows:
        for name, (count, has_unit) in parse_gres(gres_field).items():
            if count > gres.get(name, (0, has_unit))[0]:
                gres[name] = (count, has_unit)
        if disk_field.strip().isdigit():
            tmp_disk = max(tmp_disk, int(disk_field) << 20)
    out = []
    for name, (count, has_unit) in sorted(gres.items()):
        if has_unit:
            out.append((f"--gres={name}:{{size}}", count, f"--gres={name}:{_PROBE_GB}G"))
        else:       # a bare number: gigabytes, if the probe size is accepted
            out.append((f"--gres={name}:{{gb}}", count << 30, f"--gres={name}:{_PROBE_GB}"))
    if tmp_disk:
        out.append(("--tmp={size}", tmp_disk, f"--tmp={_PROBE_GB}G"))
    return out


def _sinfo_rows(partition: str | None) -> list[tuple[str, str]]:
    """(gres, tmp_disk) for each node of the partition, or of the default one."""
    out = subprocess.run(["sinfo", "-h", "-N", "-o", "%P|%G|%d"], capture_output=True,
                         text=True, timeout=30, check=True).stdout
    rows = [line.split("|") for line in out.splitlines() if line.count("|") == 2]
    if partition:
        wanted = {p.strip() for p in partition.split(",")}
        rows = [r for r in rows if r[0].rstrip("*") in wanted]
    else:
        rows = [r for r in rows if r[0].endswith("*")] or rows
    return [(r[1], r[2]) for r in rows]


def _accepted(option: str, partition: str | None) -> bool:
    command = ["sbatch", "--test-only", "-o", "/dev/null", "-J", "epidex-tmp-check"]
    if partition:
        command += ["-p", partition]
    try:
        return subprocess.run(command + [option, "--wrap", "true"], capture_output=True,
                              text=True, timeout=30).returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


def detect(partition: str | None = None) -> TmpRequest:
    """The request form this cluster accepts, its ceiling, and why."""
    if not (shutil.which("sinfo") and shutil.which("sbatch")):
        return TmpRequest(None, None, "no Slurm commands here: no temporary-disk request")
    try:
        rows = _sinfo_rows(partition)
    except (OSError, subprocess.SubprocessError) as error:
        return TmpRequest(None, None, f"sinfo failed ({error}): no temporary-disk request")
    where = f"partition {partition}" if partition else "the default partition"
    for form, ceiling, probe in candidates(rows):
        if _accepted(probe, partition):
            gb = max(1, int(ceiling * 0.9) >> 30)
            return TmpRequest(form, f"{gb}G",
                              f"temporary disk: {where} accepts {form}; the steps that write "
                              f"large temporary files ask for what they need, up to {gb}G")
    return TmpRequest(None, None,
                      f"temporary disk: {where} offers no per-job request; each step uses "
                      f"the job's or node's local temporary space")
