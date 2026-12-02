#!/usr/bin/env python3
"""Verify actual citations and the completed standalone IEEE bibliography.

Uses only Python's standard library. The bibliography width argument in
``thebibliography`` is not a reference count: actual ``bibitem`` records and
the labels written by the final LaTeX pass are checked instead.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile


INPUTS = ("main.tex", "references.bib", "main.aux", "main.bbl", "main.pdf")
CITE = re.compile(
    r"\\(?:cite|citep|citet|citealt|citealp|citeauthor|citeyear|citeyearpar)"
    r"\*?\s*(?:\[[^\]]*\]\s*)*\{([^{}]*)\}", re.S
)
BIBITEM = re.compile(r"\\bibitem\s*(?:\[([^\]]*)\]\s*)?\{([^{}]+)\}")


def without_tex_comments(text: str) -> str:
    """Remove unescaped TeX comments, retaining escaped percent characters."""
    lines = []
    for line in text.splitlines():
        for offset, character in enumerate(line):
            if character != "%":
                continue
            backslashes = 0
            previous = offset - 1
            while previous >= 0 and line[previous] == "\\":
                backslashes += 1
                previous -= 1
            if backslashes % 2 == 0:
                line = line[:offset]
                break
        lines.append(line)
    return "\n".join(lines)


def bibliography_keys(text: str) -> tuple[list[str], set[str]]:
    """Read top-level BibTeX keys without matching entries inside field values."""
    # Percent-encoded URLs inside records are data, not whole-line comments.
    text = re.sub(r"(?m)^\s*%[^\n]*", "", text)
    position = 0
    keys = []
    controls = set()
    while match := re.search(r"@([A-Za-z]+)\s*([{(])", text[position:]):
        kind = match.group(1).lower()
        opening = match.group(2)
        start = position + match.end()
        index = start
        depth = 1 if opening == "{" else 0
        quoted = False
        while index < len(text):
            character = text[index]
            if character == "\\":
                index += 2
                continue
            if character == "{":
                depth += 1
            elif character == "}":
                depth -= 1
                if opening == "{" and depth == 0:
                    break
            elif opening == "(" and depth == 0:
                if character == '"':
                    quoted = not quoted
                elif character == ")" and not quoted:
                    break
            index += 1
        if index >= len(text):
            raise ValueError(f"Unclosed BibTeX {kind} record")
        if kind not in {"comment", "preamble", "string"}:
            key_match = re.match(r"\s*([^,{}()\s]+)\s*,", text[start:index])
            if key_match is None:
                raise ValueError(f"Missing key in BibTeX {kind} record")
            key = key_match.group(1)
            if kind == "ieeetranbstctl":
                controls.add(key)
            else:
                keys.append(key)
        position = index + 1
    return keys, controls


def split_keys(groups: list[str]) -> list[str]:
    return [key.strip() for group in groups for key in group.split(",") if key.strip()]


def duplicates(values: list[str]) -> list[str]:
    return sorted(key for key, count in Counter(values).items() if count > 1)


def verify_directory(directory: Path, minimum: int = 60) -> dict:
    """Return a pass/fail receipt for this directory's actual build artifacts."""
    directory = Path(directory)
    receipt = {
        "schema_version": "1.0",
        "status": "failed",
        "minimum_references": minimum,
        "expected_count": None,
        "counts": {},
        "all_reference_sets_equal": False,
        "numeric_labels_contiguous": False,
        "reference_number_range": None,
        "forced_nocite_present": False,
        "wildcard_citation_present": False,
        "inputs": {},
        "errors": [],
    }
    errors = receipt["errors"]
    data = {}
    if minimum < 1:
        errors.append("The minimum reference count must be positive")
    for name in INPUTS:
        try:
            payload = (directory / name).read_bytes()
        except OSError as error:
            errors.append(f"Cannot read {name}: {error.strerror or type(error).__name__}")
            continue
        data[name] = payload
        receipt["inputs"][name] = {
            "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()
        }
    if errors:
        return receipt
    try:
        bib_keys, controls = bibliography_keys(data["references.bib"].decode("utf-8"))
        source = without_tex_comments(data["main.tex"].decode("utf-8"))
        aux = without_tex_comments(data["main.aux"].decode("utf-8"))
        bbl = without_tex_comments(data["main.bbl"].decode("utf-8"))
    except (UnicodeError, ValueError) as error:
        errors.append(f"Cannot parse reference inputs: {error}")
        return receipt

    source_keys = set(split_keys(CITE.findall(source))) - controls
    aux_keys = set(split_keys(re.findall(r"\\citation\s*\{([^{}]*)\}", aux))) - controls
    items = BIBITEM.findall(bbl)
    bbl_keys = [key.strip() for _, key in items]
    explicit_labels = [label.strip() for label, _ in items if label.strip()]
    resolved = [(key.strip(), label.strip()) for key, label in re.findall(
        r"\\bibcite\s*\{([^{}]+)\}\s*\{([^{}]+)\}", aux
    )]
    resolved_keys = [key for key, _ in resolved]
    resolved_labels = [label for _, label in resolved]
    expected = set(bib_keys)
    receipt["expected_count"] = len(expected)
    receipt["counts"] = {
        "bibliography_entries": len(bib_keys),
        "unique_bibliography_keys": len(expected),
        "unique_in_text_citation_keys": len(source_keys),
        "unique_aux_citation_keys": len(aux_keys),
        "rendered_bibitems": len(bbl_keys),
        "resolved_aux_labels": len(resolved_keys),
    }
    receipt["forced_nocite_present"] = bool(re.search(r"\\nocite\b", source))
    receipt["wildcard_citation_present"] = "*" in (source_keys | aux_keys)
    if receipt["forced_nocite_present"]:
        errors.append("main.tex contains nocite; every reference must be cited in the text")
    if receipt["wildcard_citation_present"]:
        errors.append("A wildcard citation would force uncited bibliography entries")
    for label, values in (
        ("BibTeX keys", bib_keys), ("bibitem keys", bbl_keys),
        ("explicit bibitem labels", explicit_labels),
        ("resolved bibliography keys", resolved_keys),
        ("resolved bibliography labels", resolved_labels),
    ):
        repeated = duplicates(values)
        if repeated:
            errors.append(f"Duplicate {label}: {', '.join(repeated)}")
    sets = {
        "in-text citations": source_keys,
        "aux citations": aux_keys,
        "rendered bibliography": set(bbl_keys),
        "resolved bibliography": set(resolved_keys),
    }
    receipt["all_reference_sets_equal"] = all(value == expected for value in sets.values())
    for label, value in sets.items():
        missing, extra = expected - value, value - expected
        if missing:
            errors.append(f"Missing from {label}: {', '.join(sorted(missing))}")
        if extra:
            errors.append(f"Absent from references.bib but present in {label}: {', '.join(sorted(extra))}")
    for label, count in receipt["counts"].items():
        if count < minimum:
            errors.append(f"{label} is {count}, below the required minimum of {minimum}")
    if resolved_labels and all(label.isdigit() for label in resolved_labels):
        numbers = [int(label) for label in resolved_labels]
        receipt["reference_number_range"] = [min(numbers), max(numbers)]
        receipt["numeric_labels_contiguous"] = sorted(numbers) == list(range(1, len(expected) + 1))
        labels_by_key = dict(resolved)
        if any(labels_by_key.get(key) != str(index) for index, key in enumerate(bbl_keys, 1)):
            errors.append("Resolved numeric labels do not match bibitem order; rerun LaTeX")
    if not receipt["numeric_labels_contiguous"]:
        errors.append("Resolved IEEE reference labels are not consecutive numbers from 1 to the bibliography count")
    if not data["main.pdf"].startswith(b"%PDF-"):
        errors.append("main.pdf is not a compiled PDF")
    if not errors:
        receipt["status"] = "passed"
    return receipt


def write_receipt(path: Path, receipt: dict) -> None:
    """Atomically replace a prior receipt, including on verification failure."""
    path = Path(path)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", prefix=".citation_check_",
                                     dir=path.parent, delete=False) as output:
        staged = Path(output.name)
        json.dump(receipt, output, indent=2, ensure_ascii=False)
        output.write("\n")
    try:
        os.replace(staged, path)
    finally:
        if staged.exists():
            staged.unlink()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--minimum", type=int, default=60)
    parser.add_argument("--output", type=Path, help="Optional JSON receipt path, relative to --directory")
    args = parser.parse_args()
    receipt = verify_directory(args.directory, args.minimum)
    if args.output is not None:
        output = args.output if args.output.is_absolute() else args.directory / args.output
        try:
            write_receipt(output, receipt)
        except OSError as error:
            receipt["status"] = "failed"
            receipt["errors"].append(f"Cannot write verification receipt: {error}")
    print(json.dumps(receipt, ensure_ascii=False, separators=(",", ":")))
    return 0 if receipt["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
