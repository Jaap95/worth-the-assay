#!/usr/bin/env python3
"""
Step 00 - Fetch.

Downloads the two files named in PLAN.md section 3 from Zenodo record 7589312
(Seal et al. 2023, J. Cheminformatics 15:56, doi:10.1186/s13321-023-00723-x),
verifies them against the checksums Zenodo publishes, and writes a manifest.

Design notes
------------
Zenodo publishes MD5 only. MD5 is adequate for detecting a truncated or
corrupted transfer, which is what this step needs, but it is not
tamper-evidence. Two mitigations:

  * The expected MD5s are PINNED below, from the record as read on
    2026-12-15. They are ALSO re-read from the Zenodo API at run time and
    compared. If the record is silently re-versioned, that disagreement is
    reported as a failure rather than quietly accepted.
  * SHA-256 is computed locally and written to the manifest, so every later
    step can pin against something stronger than MD5.

Layout (PLAN.md section 9: outputs live in a folder named for the script):

  data/zenodo_7589312/   downloaded data, nothing else, made read-only
  step00_fetch/          manifest.json, manifest.tsv, step00_fetch.log

The script is idempotent: a file already present and verifying against its
pinned checksums is not downloaded again.

Usage:  python3 -I scripts/step00_fetch.py [--force] [--project-root DIR]
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import stat
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

RECORD_ID = "7589312"
CONCEPT_DOI = "10.5281/zenodo.7589312"
API_URL = f"https://zenodo.org/api/records/{RECORD_ID}"

# The two files PLAN.md section 3 names. PLAN.md explicitly excludes
# Public_CP_filtered_9876.csv and Public_Mfp_filtered_9876.csv, which were
# feature-selected across the whole dataset before release.
WANTED = {
    "Public_assay_data_filtered_88_inchi.csv": {
        "md5": "a52895a6a8480d25343d7e7b6fdbcc24",
        "size": 2757482,
        "contents": "Hit calls, 88 assays, 9,876 compounds",
    },
    "Cell_Painting_Median_Features_Median_doses.csv": {
        "md5": "635daafefd295b1a48aeb19fc7674d55",
        "size": 1104076881,
        "contents": "Full Cell Painting features, median over median doses",
    },
}

CHUNK = 1 << 20  # 1 MiB
USER_AGENT = "worth-the-assay-step00/1.0 (research data fetch; python-urllib)"


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


class Log:
    """Write to stdout and to the step's log file at once."""

    def __init__(self, path: Path):
        self.fh = path.open("a", encoding="utf-8")

    def __call__(self, msg: str) -> None:
        line = f"[{utc_now()}] {msg}"
        print(line, flush=True)
        self.fh.write(line + "\n")
        self.fh.flush()

    def close(self) -> None:
        self.fh.close()


def fetch_record_metadata(log: Log) -> dict:
    req = urllib.request.Request(API_URL, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        meta = json.load(resp)
    log(f"Read record metadata from {API_URL}")
    return meta


def hash_file(path: Path) -> tuple[str, str, int]:
    """Return (md5, sha256, size_bytes) for an existing file."""
    md5, sha = hashlib.md5(), hashlib.sha256()
    size = 0
    with path.open("rb") as fh:
        while chunk := fh.read(CHUNK):
            md5.update(chunk)
            sha.update(chunk)
            size += len(chunk)
    return md5.hexdigest(), sha.hexdigest(), size


def make_writable(path: Path) -> None:
    if path.exists():
        path.chmod(path.stat().st_mode | stat.S_IWUSR)


def make_readonly(path: Path) -> None:
    """0444: later steps read the raw data, they never write to it."""
    path.chmod(stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)


def download(url: str, dest: Path, expected_size: int, log: Log) -> dict:
    """Stream to a .part file, hashing as we go, then move into place."""
    part = dest.with_suffix(dest.suffix + ".part")
    md5, sha = hashlib.md5(), hashlib.sha256()
    got = 0
    started = utc_now()
    t0 = time.monotonic()
    last_report = t0

    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as resp, part.open("wb") as out:
        declared = resp.headers.get("Content-Length")
        declared = int(declared) if declared else None
        if declared is not None and expected_size and declared != expected_size:
            log(
                f"  WARNING: server Content-Length {declared} != "
                f"record size {expected_size}"
            )
        while chunk := resp.read(CHUNK):
            out.write(chunk)
            md5.update(chunk)
            sha.update(chunk)
            got += len(chunk)
            now = time.monotonic()
            if expected_size and now - last_report >= 10.0:
                pct = 100.0 * got / expected_size
                rate = got / (now - t0) / 1e6
                log(f"  {got:,} / {expected_size:,} bytes ({pct:5.1f}%) {rate:.1f} MB/s")
                last_report = now

    elapsed = time.monotonic() - t0
    finished = utc_now()

    make_writable(dest)
    part.replace(dest)

    return {
        "md5": md5.hexdigest(),
        "sha256": sha.hexdigest(),
        "size_bytes": got,
        "fetch_started_utc": started,
        "fetch_finished_utc": finished,
        "fetch_duration_seconds": round(elapsed, 1),
        "mean_rate_mb_per_s": round(got / elapsed / 1e6, 2) if elapsed > 0 else None,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Step 00 - fetch and verify raw data.")
    ap.add_argument(
        "--project-root",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Project root (default: parent of scripts/).",
    )
    ap.add_argument(
        "--force",
        action="store_true",
        help="Re-download even if a verified local copy exists.",
    )
    args = ap.parse_args()

    root: Path = args.project_root.resolve()
    data_dir = root / "data" / f"zenodo_{RECORD_ID}"
    out_dir = root / "step00_fetch"
    data_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    log = Log(out_dir / "step00_fetch.log")
    log("=" * 72)
    log(f"Step 00 - Fetch | Zenodo record {RECORD_ID} ({CONCEPT_DOI})")
    log(f"Data directory:   {data_dir}")
    log(f"Output directory: {out_dir}")

    failures: list[str] = []

    try:
        meta = fetch_record_metadata(log)
    except (urllib.error.URLError, TimeoutError) as exc:
        log(f"FATAL: could not read record metadata: {exc}")
        log.close()
        return 2

    record_version = meta["metadata"].get("version")
    record_doi = meta.get("doi")
    published = {f["key"]: f for f in meta.get("files", [])}
    log(f"Record title:   {meta['metadata'].get('title', '')}")
    log(f"Record version: {record_version} | resolved DOI: {record_doi}")
    log(f"Record lists {len(published)} file(s); this step wants {len(WANTED)}.")

    entries = []

    for name, pin in WANTED.items():
        log("-" * 72)
        log(f"File: {name}")

        if name not in published:
            msg = f"{name}: not present in record {RECORD_ID}"
            log(f"  FAIL: {msg}")
            failures.append(msg)
            continue

        pub = published[name]
        pub_checksum = pub["checksum"]  # e.g. "md5:a528..."
        algo, _, pub_digest = pub_checksum.partition(":")
        pub_size = pub["size"]

        # Guard: has the record changed since the pins were taken?
        pin_ok = (algo == "md5" and pub_digest == pin["md5"] and pub_size == pin["size"])
        if pin_ok:
            log(f"  Published {algo} matches pinned value ({pub_digest}).")
        else:
            msg = (
                f"{name}: record no longer matches pinned values "
                f"(published {algo}:{pub_digest} size {pub_size}; "
                f"pinned md5:{pin['md5']} size {pin['size']})"
            )
            log(f"  FAIL: {msg}")
            failures.append(msg)
            continue

        dest = data_dir / name
        url = pub["links"]["self"]
        timing: dict = {}

        if dest.exists() and not args.force:
            log("  Local copy present; hashing instead of re-downloading.")
            md5, sha256, size = hash_file(dest)
            timing = {
                "fetch_started_utc": None,
                "fetch_finished_utc": None,
                "fetch_duration_seconds": None,
                "mean_rate_mb_per_s": None,
                "note": "pre-existing local copy, re-verified not re-downloaded",
            }
            if md5 != pin["md5"]:
                log("  Local copy FAILED verification; re-downloading.")
                dl = download(url, dest, pub_size, log)
                md5, sha256, size = dl["md5"], dl["sha256"], dl["size_bytes"]
                timing = {k: v for k, v in dl.items() if k.startswith(("fetch_", "mean_"))}
        else:
            log(f"  Downloading {pub_size:,} bytes from {url}")
            dl = download(url, dest, pub_size, log)
            md5, sha256, size = dl["md5"], dl["sha256"], dl["size_bytes"]
            timing = {k: v for k, v in dl.items() if k.startswith(("fetch_", "mean_"))}

        size_ok = size == pub_size
        md5_ok = md5 == pub_digest == pin["md5"]
        verified = bool(size_ok and md5_ok)

        log(f"  size   : {size:,} bytes  ({'ok' if size_ok else 'MISMATCH'})")
        log(f"  md5    : {md5}  ({'ok' if md5_ok else 'MISMATCH'})")
        log(f"  sha256 : {sha256}")

        if verified:
            make_readonly(dest)
            log("  Verified. File set read-only (0444).")
        else:
            msg = f"{name}: checksum or size mismatch after download"
            log(f"  FAIL: {msg}")
            failures.append(msg)

        entry = {
            "file": name,
            "path": str(dest.relative_to(root)),
            "contents": pin["contents"],
            "size_bytes": size,
            "size_mb": round(size / 1e6, 2),
            "expected_size_bytes": pub_size,
            "size_matches": size_ok,
            "checksum_md5": md5,
            "published_checksum_md5": pub_digest,
            "md5_matches_published": md5_ok,
            "checksum_sha256": sha256,
            "sha256_source": "computed locally; Zenodo publishes md5 only",
            "source_url": url,
            "verified": verified,
            "mode_after_fetch": "0444 (read-only)" if verified else "unchanged",
        }
        entry.update(timing)
        entries.append(entry)

    manifest = {
        "step": "step00_fetch",
        "script": str(Path(__file__).resolve().relative_to(root)),
        "generated_utc": utc_now(),
        "source": {
            "repository": "Zenodo",
            "record_id": RECORD_ID,
            "concept_doi": CONCEPT_DOI,
            "resolved_doi": record_doi,
            "record_version": record_version,
            "record_title": meta["metadata"].get("title"),
            "api_url": API_URL,
            "paper_doi": "10.1186/s13321-023-00723-x",
        },
        "checksum_policy": (
            "Zenodo publishes md5 only. Expected md5 and size are pinned in the "
            "script from the record as read 2026-12-15, re-read from the API at "
            "run time, and both must agree with the downloaded bytes. sha256 is "
            "computed locally so later steps can pin something stronger."
        ),
        "excluded_by_plan": [
            "Public_CP_filtered_9876.csv",
            "Public_Mfp_filtered_9876.csv",
        ],
        "excluded_reason": (
            "PLAN.md section 3: both were feature-selected across the whole "
            "dataset before release, which would leak test-set information "
            "into the morphology arm."
        ),
        "data_directory": str(data_dir.relative_to(root)),
        "files": entries,
        "all_verified": bool(entries) and not failures,
        "failures": failures,
    }

    manifest_path = out_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    # Flat table with explicit headers and units (PLAN.md section 9).
    tsv_path = out_dir / "manifest.tsv"
    cols = [
        ("file_name", "file"),
        ("size_bytes", "size_bytes"),
        ("size_mb", "size_mb"),
        ("checksum_md5_hex", "checksum_md5"),
        ("published_checksum_md5_hex", "published_checksum_md5"),
        ("checksum_sha256_hex", "checksum_sha256"),
        ("fetch_finished_utc_iso8601", "fetch_finished_utc"),
        ("fetch_duration_seconds", "fetch_duration_seconds"),
        ("verified_bool", "verified"),
    ]
    with tsv_path.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(c[0] for c in cols) + "\n")
        for e in entries:
            fh.write("\t".join(str(e.get(c[1], "")) for c in cols) + "\n")

    log("=" * 72)
    log(f"Manifest written: {manifest_path}")
    log(f"Table written:    {tsv_path}")
    if failures:
        log(f"STEP 00 FAILED with {len(failures)} problem(s):")
        for f in failures:
            log(f"  - {f}")
    else:
        log(f"STEP 00 OK - {len(entries)} file(s) fetched and verified.")
    log.close()
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
