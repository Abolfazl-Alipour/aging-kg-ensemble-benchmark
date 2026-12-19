#!/usr/bin/env python3
"""Fetch third-party sources from their original locations.

Nothing here redistributes OptimusKG, PrimeKG, or TxGNN edge data.
Review each source license before use (see NOTICE.md).

Sources (all pinned):
  optimuskg   OptimusKG v2.0, Harvard Dataverse doi:10.7910/DVN/IYNGEV.
              Downloads the 37 stratified per-type Parquet files listed in
              configs/m1_trackd.yaml into <out>/optimuskg/{nodes,edges}/.
              Each file is verified against the Dataverse size and the
              SHA-256 pinned in configs/m1_trackd.yaml (Dataverse MD5
              metadata is stale for some replaced files in this dataset,
              so MD5 is checked as an advisory warning only).
  mondo       Mondo Disease Ontology v2026-07-06 (CC BY 4.0) into
              <out>/mondo/mondo.obo; byte size verified.
  biopathnet  BioPathNet code (MIT), cloned into <out>/BioPathNet and
              checked out at pinned commit b051a90.
  txgnn       TxGNN code (MIT), cloned into <out>/TxGNN and checked out at
              pinned commit 1000aac when that commit exists in the clone;
              otherwise HEAD is recorded and reported.
  primekg     PrimeKG, Harvard Dataverse doi:10.7910/DVN/IXA7BM. Downloads
              kg.csv, node.csv (Dataverse nodes.tab) and edges.csv, the
              files the reanalysis code reads, into <out>/primekg/,
              verified by exact size (MD5 advisory;
              Dataverse MD5 metadata is stale for some replaced files).

Downloads are resumable: a file that already exists and verifies is
skipped, and a partial .part file is continued with an HTTP Range request
when the server supports it. A JSON record of what was fetched (sizes,
hashes, git commits) is written to <out>/SOURCES.json.

Usage:
  python3 scripts/download_sources.py [--only optimuskg,mondo,...]
                                      [--out downloads] [--force]
                                      [--max-files N]   (smoke tests)

Exit code is nonzero if any requested source failed.
"""

import argparse
import hashlib
import json
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
USER_AGENT = "disease-held-out-benchmark-download/1.0"

OPTIMUSKG_DOI = "doi:10.7910/DVN/IYNGEV"
OPTIMUSKG_VERSION = "2.0"
MONDO_VERSION = "v2026-07-06"
MONDO_URL = (
    "https://github.com/monarch-initiative/mondo/releases/download/"
    f"{MONDO_VERSION}/mondo.obo"
)
MONDO_BYTES = 52967808
BIOPATHNET_URL = "https://github.com/emyyue/BioPathNet"
BIOPATHNET_COMMIT = "b051a90"
TXGNN_URL = "https://github.com/mims-harvard/TxGNN"
TXGNN_COMMIT = "1000aac"
PRIMEKG_DOI = "doi:10.7910/DVN/IXA7BM"
# Files the reanalysis code reads (code/biopathnet_reanalysis/): kg.csv is
# the PrimeKG edge list TxGNN split generation consumes; the node/edge
# tables are Dataverse file ids 6180617/6180616. The node table is named
# nodes.tab on Dataverse and node.csv in the reanalysis code, so it is
# saved under the latter name. Maps Dataverse filename -> local filename.
PRIMEKG_FILES = {"kg.csv": "kg.csv", "nodes.tab": "node.csv", "edges.csv": "edges.csv"}

SOURCES = ("optimuskg", "mondo", "biopathnet", "txgnn", "primekg")


def log(msg: str) -> None:
    print(msg, flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def http_get_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as resp:
        return json.loads(resp.read().decode("utf-8"))


def download_file(
    url: str,
    dest: Path,
    expected_size: int | None = None,
    expected_md5: str | None = None,
    expected_sha256: str | None = None,
    force: bool = False,
) -> dict:
    """Download url to dest with verification; skip if already verified.

    Partial downloads land in dest + ".part" and are resumed with a Range
    request when possible. Raises RuntimeError on verification failure.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)

    def verified(path: Path) -> bool:
        if not path.is_file():
            return False
        if expected_size is not None and path.stat().st_size != expected_size:
            return False
        if expected_sha256 is not None:
            return sha256_file(path) == expected_sha256.lower()
        # No SHA-256 pin: exact size is the skip criterion (MD5 metadata
        # can be stale; see the advisory warning in the download path).
        return expected_size is not None

    if not force and verified(dest):
        log(f"  skip (already verified): {dest} ({dest.stat().st_size} bytes)")
        return {"path": str(dest), "bytes": dest.stat().st_size, "sha256": sha256_file(dest),
                "md5": expected_md5, "status": "skipped-verified"}

    part = dest.with_name(dest.name + ".part")
    if part.exists() and expected_size is not None and part.stat().st_size > expected_size:
        part.unlink()  # corrupt oversized partial; start over
    last_error: Exception | None = None
    # A complete .part (e.g. verification failed on a previous run) needs no
    # network round trip; fall through to verification below.
    attempts = range(0) if (
        part.exists() and expected_size is not None
        and part.stat().st_size == expected_size and not force
    ) else range(1, 4)
    for attempt in attempts:
        try:
            offset = part.stat().st_size if part.exists() and not force else 0
            if force and part.exists():
                part.unlink()
                offset = 0
            headers = {"User-Agent": USER_AGENT}
            if offset:
                headers["Range"] = f"bytes={offset}-"
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=300) as resp:
                if offset and resp.status != 206:
                    offset = 0  # server ignored the Range request; start over
                mode = "ab" if offset else "wb"
                done = offset
                with part.open(mode) as fh:
                    while True:
                        chunk = resp.read(1 << 20)
                        if not chunk:
                            break
                        fh.write(chunk)
                        done += len(chunk)
            break
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            last_error = exc
            log(f"  attempt {attempt} failed for {dest.name}: {exc}")
            if attempt < 3:
                time.sleep(5 * attempt)
    else:
        if attempts:
            raise RuntimeError(f"download failed after 3 attempts: {url} ({last_error})")

    if expected_size is not None and part.stat().st_size != expected_size:
        raise RuntimeError(
            f"size mismatch for {dest}: got {part.stat().st_size}, expected {expected_size}"
        )
    digest = sha256_file(part)
    if expected_sha256 is not None and digest != expected_sha256.lower():
        raise RuntimeError(
            f"SHA-256 mismatch for {dest}: got {digest}, expected {expected_sha256}"
        )
    md5_match = None
    if expected_md5 is not None:
        md5_match = md5_file(part) == expected_md5.lower()
        if not md5_match:
            # Dataverse MD5 metadata is stale for replaced files in these
            # datasets (size matches exactly and, for OptimusKG, the pinned
            # SHA-256 matches), so MD5 is advisory; size and SHA-256 pins
            # are the hard checks, and the served SHA-256 is recorded.
            log(f"  WARNING: Dataverse MD5 metadata stale for {dest.name} "
                "(size verified; keeping the file, SHA-256 recorded)")
    part.replace(dest)
    log(f"  downloaded: {dest} ({dest.stat().st_size} bytes, sha256 {digest[:16]}...)")
    return {"path": str(dest), "bytes": dest.stat().st_size, "sha256": digest,
            "md5": expected_md5, "md5_match": md5_match, "status": "downloaded"}


def dataverse_files(doi: str, version: str | None) -> list[dict]:
    """File list from Dataverse metadata: relpath, id, size, md5 per file."""
    if version:
        url = (
            "https://dataverse.harvard.edu/api/datasets/:persistentId/versions/"
            f"{version}?persistentId={doi}"
        )
    else:
        url = f"https://dataverse.harvard.edu/api/datasets/:persistentId?persistentId={doi}"
    meta = http_get_json(url)
    version_meta = meta["data"]["latestVersion"] if version is None else meta["data"]
    files = []
    for entry in version_meta.get("files", []):
        data_file = entry.get("dataFile", {})
        directory = entry.get("directoryLabel", "").strip("/")
        filename = data_file.get("filename", "")
        relpath = f"{directory}/{filename}" if directory else filename
        checksum = data_file.get("checksum", {})
        files.append(
            {
                "relpath": relpath,
                "filename": filename,
                "id": data_file.get("id"),
                "size": data_file.get("filesize"),
                "md5": checksum.get("value") if checksum.get("type", "").upper() == "MD5" else None,
            }
        )
    return files


def dataverse_download(file_id: int, dest: Path, size, md5, force: bool,
                       sha256: str | None = None) -> dict:
    url = f"https://dataverse.harvard.edu/api/access/datafile/{file_id}"
    return download_file(url, dest, expected_size=size, expected_md5=md5,
                         expected_sha256=sha256, force=force)


def optimuskg_file_list() -> list[str]:
    """The 37 stratified Parquet paths from configs/m1_trackd.yaml."""
    config = REPO_ROOT / "configs" / "m1_trackd.yaml"
    if not config.is_file():
        raise RuntimeError(f"missing {config}; cannot determine the OptimusKG file list")
    files = re.findall(r"^\s*-\s+((?:nodes|edges)/\S+\.parquet)\s*$",
                       config.read_text(encoding="utf-8"), flags=re.MULTILINE)
    if len(files) != 37:
        raise RuntimeError(f"expected 37 OptimusKG files in {config}, found {len(files)}")
    return files


def optimuskg_sha256_pins() -> dict[str, str]:
    """Pinned SHA-256 per OptimusKG file from configs/m1_trackd.yaml."""
    config = REPO_ROOT / "configs" / "m1_trackd.yaml"
    pins = dict(re.findall(r"^\s+((?:nodes|edges)/\S+\.parquet):\s+([0-9a-f]{64})\s*$",
                           config.read_text(encoding="utf-8"), flags=re.MULTILINE))
    if len(pins) != 37:
        raise RuntimeError(f"expected 37 SHA-256 pins in {config}, found {len(pins)}")
    return pins


def fetch_optimuskg(out: Path, force: bool, max_files: int | None) -> dict:
    wanted = optimuskg_file_list()
    log(f"OptimusKG {OPTIMUSKG_VERSION} ({OPTIMUSKG_DOI}): {len(wanted)} files")
    available = {f["relpath"]: f for f in dataverse_files(OPTIMUSKG_DOI, OPTIMUSKG_VERSION)}
    missing = [rel for rel in wanted if rel not in available]
    if missing:
        raise RuntimeError(
            "Dataverse metadata has no match for: " + ", ".join(missing)
            + f" (metadata lists {len(available)} files)"
        )
    if max_files:
        wanted = wanted[:max_files]
        log(f"  --max-files {max_files}: fetching only the first {len(wanted)}")
    pins = optimuskg_sha256_pins()
    records = []
    for rel in wanted:
        meta = available[rel]
        records.append(dataverse_download(meta["id"], out / "optimuskg" / rel,
                                          meta["size"], meta["md5"], force,
                                          sha256=pins[rel]))
    return {"doi": OPTIMUSKG_DOI, "version": OPTIMUSKG_VERSION, "files": records}


def fetch_mondo(out: Path, force: bool) -> dict:
    log(f"Mondo {MONDO_VERSION}: {MONDO_URL}")
    record = download_file(MONDO_URL, out / "mondo" / "mondo.obo",
                           expected_size=MONDO_BYTES, force=force)
    return {"version": MONDO_VERSION, "url": MONDO_URL, "files": [record]}


def fetch_primekg(out: Path, force: bool, max_files: int | None) -> dict:
    log(f"PrimeKG ({PRIMEKG_DOI})")
    available = dataverse_files(PRIMEKG_DOI, None)
    log(f"  Dataverse metadata lists {len(available)} files:")
    for f in available:
        log(f"    {f['relpath']} (id {f['id']}, {f['size']} bytes)")
    by_name = {f["filename"]: f for f in available}
    wanted = [name for name in PRIMEKG_FILES if name in by_name]
    absent = [name for name in PRIMEKG_FILES if name not in by_name]
    if absent:
        log(f"  WARNING: not in Dataverse metadata, not downloaded: {', '.join(absent)}")
    if not wanted:
        raise RuntimeError("none of the expected PrimeKG files found in Dataverse metadata")
    if max_files:
        wanted = wanted[:max_files]
    records = []
    for name in wanted:
        meta = by_name[name]
        records.append(dataverse_download(meta["id"], out / "primekg" / PRIMEKG_FILES[name],
                                          meta["size"], meta["md5"], force))
    return {"doi": PRIMEKG_DOI, "files": records, "absent_from_metadata": absent}


def git(*args: str, check: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], check=check, capture_output=True, text=True)


def fetch_git(out: Path, dirname: str, url: str, commit: str, force: bool) -> dict:
    dest = out / dirname
    log(f"{dirname}: {url} at {commit}")
    if dest.exists() and not (dest / ".git").exists():
        raise RuntimeError(f"{dest} exists but is not a git clone; move it aside and retry")
    if not dest.exists():
        proc = git("clone", url, str(dest), check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"git clone failed: {proc.stderr.strip()}")
    else:
        log(f"  clone already present: {dest}")
        git("-C", str(dest), "fetch", "--all", "--tags", check=False)
    # Check out the pinned commit when the clone contains it.
    exists = git("-C", str(dest), "cat-file", "-e", f"{commit}^{{commit}}", check=False)
    if exists.returncode == 0:
        proc = git("-C", str(dest), "checkout", "--detach", commit, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"git checkout {commit} failed: {proc.stderr.strip()}")
        checked_out = commit
    else:
        checked_out = None
        log(f"  WARNING: pinned commit {commit} not found in {dirname}; leaving HEAD as is")
    head = git("-C", str(dest), "rev-parse", "HEAD").stdout.strip()
    log(f"  HEAD: {head}" + ("" if checked_out else f" (pinned {commit} NOT checked out)"))
    return {"url": url, "pinned_commit": commit, "checked_out": checked_out, "head": head,
            "path": str(dest)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--only",
        default=",".join(SOURCES),
        help=f"comma-separated subset of {','.join(SOURCES)} (default: all)",
    )
    parser.add_argument("--out", type=Path, default=Path("downloads"))
    parser.add_argument("--force", action="store_true",
                        help="re-download even when existing files verify")
    parser.add_argument("--max-files", type=int, default=None,
                        help="cap OptimusKG/PrimeKG downloads (smoke tests)")
    args = parser.parse_args()

    only = [s.strip().lower() for s in args.only.split(",") if s.strip()]
    unknown = set(only) - set(SOURCES)
    if unknown:
        parser.error(f"unknown sources: {sorted(unknown)} (choose from {SOURCES})")

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    record_path = out / "SOURCES.json"
    record: dict = {}
    if record_path.is_file():
        try:
            record = json.loads(record_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            record = {}

    failures: dict[str, str] = {}
    fetchers = {
        "optimuskg": lambda: fetch_optimuskg(out, args.force, args.max_files),
        "mondo": lambda: fetch_mondo(out, args.force),
        "biopathnet": lambda: fetch_git(out, "BioPathNet", BIOPATHNET_URL,
                                        BIOPATHNET_COMMIT, args.force),
        "txgnn": lambda: fetch_git(out, "TxGNN", TXGNN_URL, TXGNN_COMMIT, args.force),
        "primekg": lambda: fetch_primekg(out, args.force, args.max_files),
    }
    for name in SOURCES:
        if name not in only:
            continue
        try:
            record[name] = fetchers[name]()
        except Exception as exc:  # keep fetching the remaining sources
            failures[name] = str(exc)
            log(f"ERROR [{name}]: {exc}")
        record_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")

    if failures:
        log(f"\nFAILED sources: {', '.join(sorted(failures))}")
        return 1
    log(f"\nDone. Record written to {record_path}")
    log("Next: python3 code/exports/build_exports.py "
        f"--downloads {out} --work work")
    return 0


if __name__ == "__main__":
    sys.exit(main())
