#!/usr/bin/env python3
"""Package the compiled IEEE manuscript and its unchanged saved result tables.

This script copies document inputs and completed-analysis files only. It never
imports an experiment runner, fits a model, evaluates outcomes, or compiles TeX.
Run build.sh first, then run this script with an explicit output directory.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import sys
import tempfile
import zipfile

from verify_references import verify_directory


HERE = Path(__file__).resolve().parent
PINNED_COMMIT = "f03eb30bfb4c3efcbf9651613394f87624a9fb77"
REPOSITORY_URL = "https://github.com/TshepoGobonamang/bio-rl-grn"
SAVED_FILE_COUNT = 32
MANIFEST_PATH = "supplementary_data/SAVED_RESULTS_MANIFEST.json"
SAVED_ARCHIVE_PREFIX = "supplementary_data/saved_results/"

ROOT_INPUTS = (
    "main.tex",
    "references.bib",
    "build_ieee.py",
    "source_ieee.md",
    "build.sh",
    "package_manuscript.py",
    "verify_references.py",
    "CITATION_CHECK.json",
    "CITATION_MAP.csv",
    "IEEEtran.cls",
    "IEEEtran.bst",
    "validation.json",
    "SOURCE_PROVENANCE.json",
    "REFERENCE_AUDIT.json",
    ".gitignore",
)
FIGURE_INPUTS = (
    "figures/F01_design.pdf",
    "figures/F02_synthetic_evaluation.pdf",
    "figures/F03_k562_prediction.pdf",
    "figures/F04_source_influence.pdf",
)
SUPPLEMENT_INPUTS = (
    "supplementary_data/table_E1_k562_eight_case_results_full_precision.csv",
    "supplementary_data/table_E2_synthetic_secondary_contrasts_full_precision.csv",
    "supplementary_data/table_E3_source_utility_and_weights_full_precision.csv",
    "supplementary_data/README.md",
    MANIFEST_PATH,
)


class PackagingError(ValueError):
    """A required document or pinned saved-result input is inconsistent."""


def sha256(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def safe_relative_path(value: object) -> PurePosixPath:
    if not isinstance(value, str) or not value or "\\" in value:
        raise PackagingError(f"Invalid package path: {value!r}")
    path = PurePosixPath(value)
    if path.is_absolute() or any(part in ("", ".", "..") for part in path.parts):
        raise PackagingError(f"Invalid package path: {value!r}")
    if path.as_posix() != value:
        raise PackagingError(f"Noncanonical package path: {value!r}")
    return path


def read_local_input(root: Path, relative: str) -> bytes:
    path = root.joinpath(*safe_relative_path(relative).parts)
    if path.is_symlink() or not path.is_file():
        raise PackagingError(f"Required regular input file is missing: {path}")
    try:
        path.resolve().relative_to(root.resolve())
    except ValueError as exc:
        raise PackagingError(f"Input is outside the declared directory: {path}") from exc
    return path.read_bytes()


def load_saved_manifest(payload: bytes) -> list[dict]:
    try:
        manifest = json.loads(payload)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise PackagingError("The saved-results manifest is not valid JSON") from exc
    if not isinstance(manifest, dict):
        raise PackagingError("The saved-results manifest must be a JSON object")
    if manifest.get("schema_version") != "1.0":
        raise PackagingError("Unsupported saved-results manifest schema")
    if manifest.get("source_commit") != PINNED_COMMIT:
        raise PackagingError("The saved-results manifest has a different source commit")
    entries = manifest.get("files")
    if not isinstance(entries, list) or len(entries) != SAVED_FILE_COUNT:
        raise PackagingError(f"The manifest must contain exactly {SAVED_FILE_COUNT} saved files")
    if manifest.get("file_count") != SAVED_FILE_COUNT:
        raise PackagingError("The saved-results manifest file_count is inconsistent")
    repo_paths: set[str] = set()
    archive_paths: set[str] = set()
    for entry in entries:
        if not isinstance(entry, dict):
            raise PackagingError("Each saved-results entry must be an object")
        repo_path = safe_relative_path(entry.get("repo_path"))
        archive_path = safe_relative_path(entry.get("archive_path"))
        if repo_path.parts[:2] != ("paper", "data") or len(repo_path.parts) < 3:
            raise PackagingError(f"Saved input is outside paper/data: {repo_path}")
        if repo_path.suffix not in (".csv", ".json"):
            raise PackagingError(f"Unsupported saved-result type: {repo_path}")
        expected_archive = SAVED_ARCHIVE_PREFIX + "/".join(repo_path.parts[2:])
        if archive_path.as_posix() != expected_archive:
            raise PackagingError(f"Saved-result archive path does not match its source: {repo_path}")
        if entry.get("pinned_url") != f"{REPOSITORY_URL}/blob/{PINNED_COMMIT}/{repo_path}":
            raise PackagingError(f"Saved-result pinned URL is inconsistent: {repo_path}")
        digest = entry.get("sha256")
        if not isinstance(digest, str) or re.fullmatch(r"[0-9a-f]{64}", digest) is None:
            raise PackagingError(f"Invalid SHA256 for {repo_path}")
        size = entry.get("bytes")
        if type(size) is not int or size < 0:
            raise PackagingError(f"Invalid byte count for {repo_path}")
        if str(repo_path) in repo_paths or str(archive_path) in archive_paths:
            raise PackagingError("Duplicate saved-result manifest entry")
        repo_paths.add(str(repo_path))
        archive_paths.add(str(archive_path))
    return entries


def saved_result_payloads(entries: list[dict]) -> tuple[dict[str, bytes], str]:
    repository_data = HERE.parent / "data"
    bundled_data = HERE / "supplementary_data" / "saved_results"
    if repository_data.exists():
        if not repository_data.is_dir():
            raise PackagingError(f"Expected a saved-results directory: {repository_data}")
        data_root, mode = repository_data, "repository_paper_data"
    elif bundled_data.is_dir():
        data_root, mode = bundled_data, "bundled_saved_results"
    else:
        raise PackagingError(
            "Neither ../data nor supplementary_data/saved_results is available. "
            "Use the repository checkout or unpack the complete source ZIP."
        )
    payloads = {}
    for entry in entries:
        relative = "/".join(PurePosixPath(entry["repo_path"]).parts[2:])
        payload = read_local_input(data_root, relative)
        if len(payload) != entry["bytes"] or sha256(payload) != entry["sha256"]:
            raise PackagingError(
                f"Saved result differs from pinned manifest: {data_root / relative}"
            )
        payloads[entry["archive_path"]] = payload
    return payloads, mode


def collect_archive_inputs() -> tuple[dict[str, bytes], str]:
    # Automatically retain current and future root-level documentation, including
    # author-review notes and REVISION_HISTORY.md, without collecting build outputs.
    documentation = [p.name for p in HERE.glob("*.md") if p.is_file()]
    names = sorted(set(ROOT_INPUTS + FIGURE_INPUTS + SUPPLEMENT_INPUTS + tuple(documentation)))
    payloads = {name: read_local_input(HERE, name) for name in names}
    entries = load_saved_manifest(payloads[MANIFEST_PATH])
    saved, mode = saved_result_payloads(entries)
    if payloads.keys() & saved.keys():
        raise PackagingError("Saved-result paths collide with document inputs")
    payloads.update(saved)
    return payloads, mode


def verify_citation_build() -> dict:
    """Require a current successful build receipt and a complete citation map."""
    observed = verify_directory(HERE, minimum=60)
    if observed["status"] != "passed":
        raise PackagingError("Citation verification failed: " + "; ".join(observed["errors"]))
    try:
        recorded = json.loads(read_local_input(HERE, "CITATION_CHECK.json"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise PackagingError("CITATION_CHECK.json is not valid JSON; run sh build.sh") from exc
    if recorded != observed:
        raise PackagingError("Citation receipt differs from the current build; run sh build.sh")
    rows = list(csv.DictReader(io.StringIO(read_local_input(HERE, "CITATION_MAP.csv").decode("utf-8"))))
    labels = dict(re.findall(r"\\bibcite\s*\{([^{}]+)\}\s*\{([^{}]+)\}",
                             read_local_input(HERE, "main.aux").decode("utf-8")))
    if (len(rows) != observed["expected_count"]
            or len({row.get("citation_key") for row in rows}) != len(rows)
            or any(labels.get(row.get("citation_key")) != row.get("reference_number")
                   or not row.get("cited_in_sections") for row in rows)):
        raise PackagingError("CITATION_MAP.csv does not match the current cited references")
    return observed


def write_deterministic_zip(path: Path, payloads: dict[str, bytes], date: datetime) -> None:
    timestamp = (date.year, date.month, date.day, 0, 0, 0)
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name in sorted(payloads):
            info = zipfile.ZipInfo(name, date_time=timestamp)
            info.create_system = 3
            info.compress_type = zipfile.ZIP_DEFLATED
            mode = 0o755 if name in ("build.sh", "package_manuscript.py") else 0o644
            info.external_attr = (stat.S_IFREG | mode) << 16
            archive.writestr(info, payloads[name], compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    # Verify the actual archive bytes and member inventory before publishing it.
    with zipfile.ZipFile(path) as archive:
        if archive.namelist() != sorted(payloads):
            raise PackagingError("Written source ZIP has an unexpected member inventory")
        for name, expected in payloads.items():
            if archive.read(name) != expected:
                raise PackagingError(f"Written source ZIP differs from its input: {name}")


def parse_date(value: str) -> datetime:
    if re.fullmatch(r"\d{4}_\d{2}_\d{2}", value) is None:
        raise argparse.ArgumentTypeError("Use a date in YYYY_MM_DD format")
    try:
        date = datetime.strptime(value, "%Y_%m_%d")
    except ValueError as exc:
        raise argparse.ArgumentTypeError("The package date is not a valid calendar date") from exc
    if not 1980 <= date.year <= 2107:
        raise argparse.ArgumentTypeError("The package date must be representable in a ZIP header (1980–2107)")
    return date


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", required=True, type=Path, help="Directory for the PDF, TEX and source ZIP")
    parser.add_argument("--date", default="2026_12_02", type=parse_date, help="Output date as YYYY_MM_DD (default: 2026_12_02)")
    args = parser.parse_args()
    try:
        citations = verify_citation_build()
        payloads, saved_mode = collect_archive_inputs()
        pdf = read_local_input(HERE, "main.pdf")
        if not pdf.startswith(b"%PDF-"):
            raise PackagingError("main.pdf is not a compiled PDF; run sh build.sh first")
        date_text = args.date.strftime("%Y_%m_%d")
        edition = f"{citations['expected_count']}refs_verified_{date_text}"
        manuscript_stem = f"GCEV_IEEE_Manuscript_{edition}"
        filenames = [
            manuscript_stem + ".pdf",
            manuscript_stem + ".tex",
            f"GCEV_IEEE_LaTeX_Source_{edition}.zip",
        ]
        # Include the exact verified review PDF, with a distinct filename from
        # main.pdf so a clean source build still creates its own output.
        payloads[filenames[0]] = pdf
        output_dir = args.out_dir.expanduser().resolve()
        output_dir.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="gcev_package_", dir=output_dir) as temporary:
            stage = Path(temporary)
            (stage / filenames[0]).write_bytes(pdf)
            (stage / filenames[1]).write_bytes(payloads["main.tex"])
            write_deterministic_zip(stage / filenames[2], payloads, args.date)
            outputs = []
            for filename in filenames:
                file = stage / filename
                content = file.read_bytes()
                outputs.append({"path": str(output_dir / filename), "bytes": len(content), "sha256": sha256(content)})
            for filename in filenames:
                os.replace(stage / filename, output_dir / filename)
        print(json.dumps({
            "date": date_text,
            "verified_references": citations["expected_count"],
            "compiled_pdf_in_zip": filenames[0],
            "archive_members": len(payloads),
            "saved_results_files": SAVED_FILE_COUNT,
            "saved_results_source": saved_mode,
            "saved_results_commit": PINNED_COMMIT,
            "outputs": outputs,
        }, indent=2))
        return 0
    except (PackagingError, OSError, zipfile.BadZipFile) as exc:
        print(f"Packaging failed: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
