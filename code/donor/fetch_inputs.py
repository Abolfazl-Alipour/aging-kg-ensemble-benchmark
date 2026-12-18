#!/usr/bin/env python3
"""Stream exact Beast inputs for the donor arm into donor/cache/.

No files are written on Beast. Every transfer is stdout from a read-only
remote command, redirected locally under donor/cache/.
"""
import hashlib
import json
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache"
SSH = str(Path.home() / "workspace/tools/home-ssh.sh")
ROOT = "/path/to/regrade"
UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]


def stream(remote_cmd: str, dest: Path) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with open(dest, "wb") as fh:
        proc = subprocess.run([SSH, "beast", remote_cmd], stdout=fh,
                              stderr=subprocess.PIPE)
    if proc.returncode != 0:
        raise RuntimeError(f"{remote_cmd} failed: {proc.stderr.decode()[:2000]}")
    data = dest.read_bytes()
    return {"path": str(dest.relative_to(HERE)), "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(),
            "remote_command": remote_cmd, "seconds": round(time.time() - t0, 3)}


def main() -> None:
    manifest = {"beast_head_command":
                "git -C /path/to/home/projects/agescape-revision rev-parse --short HEAD",
                "files": []}
    head = subprocess.run(
        [SSH, "beast",
         "git -C /path/to/home/projects/agescape-revision rev-parse --short HEAD"],
        capture_output=True, text=True, check=True)
    manifest["beast_head"] = head.stdout.strip()
    for unit in UNITS:
        export = unit.replace(":", "__") + "_keep_disphe"
        exp = f"{ROOT}/extract/persist/data_processed/m2/lodo_exports/{export}"
        out = CACHE / export
        jobs = [
            (f"cat {exp}/train2.txt", out / "train2.txt"),
            (f"cat {exp}/valid.txt", out / "valid.txt"),
            (f"cat {exp}/test.txt", out / "test.txt"),
            (f"cat {exp}/strip_list.json", out / "strip_list.json"),
            (f"cat {ROOT}/outputs/baselines/{export}.npz", out / "baseline.npz"),
            (f"cat {ROOT}/outputs/baselines/{export}.json", out / "baseline.json"),
            # Deployable similarity uses only PHENOTYPE_PRESENT rows of train1.
            (f"grep -P '\\tPHENOTYPE_PRESENT\\t' {exp}/train1.txt",
             out / "phenotype_present.tsv"),
            # Names for train2 donor sources plus the target, from entity_names.
            ("python3 -c \""
             "import sys; "
             f"donors=set(l.split(chr(9))[0] for l in open('{exp}/train2.txt')); "
             f"donors.add('{unit}'); "
             f"[sys.stdout.write(l) for l in open('{exp}/entity_names.txt') "
             "if l.split(chr(9))[0] in donors]\"",
             out / "donor_names.tsv"),
        ]
        for cmd, dest in jobs:
            info = stream(cmd, dest)
            info["unit"] = unit
            manifest["files"].append(info)
            print(unit, dest.name, info["bytes"], flush=True)
    (CACHE / "fetch_manifest.json").write_text(json.dumps(manifest, indent=1))
    print("beast_head", manifest["beast_head"], "files", len(manifest["files"]))


if __name__ == "__main__":
    main()
