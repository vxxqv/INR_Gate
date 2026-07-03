"""CSV, JSON, scalar-parsing, and provenance helpers."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Iterable


class DataContractError(ValueError):
    """Raised when an input table violates the frozen schema."""


TRUE_VALUES = {"true", "1", "yes", "y"}
FALSE_VALUES = {"false", "0", "no", "n"}


def read_csv_rows(path: str | Path, required_columns: Iterable[str] = ()) -> list[dict[str, str]]:
    """Read a nonempty UTF-8 CSV after checking required columns."""
    path = Path(path)
    if not path.is_file():
        raise DataContractError(f"Input file does not exist: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = set(reader.fieldnames or [])
        missing = sorted(set(required_columns) - fields)
        if missing:
            raise DataContractError(f"{path.name} missing columns: {', '.join(missing)}")
        rows = [dict(row) for row in reader]
    if not rows:
        raise DataContractError(f"Input table is empty: {path}")
    return rows


def write_csv_rows(path: str | Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    """Write rows deterministically while preserving first-seen field order."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = []
        seen: set[str] = set()
        for row in rows:
            for key in row:
                if key not in seen:
                    seen.add(key)
                    fieldnames.append(key)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "" if v is None else v for k, v in row.items()})


def write_json(path: str | Path, value: object) -> None:
    """Write stable, indented UTF-8 JSON with sorted keys."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def parse_bool(value: object, field: str) -> bool:
    """Parse a strict, human-readable Boolean field."""
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in TRUE_VALUES:
        return True
    if text in FALSE_VALUES:
        return False
    raise DataContractError(f"{field} must be a recognized boolean; got {value!r}")


def parse_int(value: object, field: str, minimum: int = 0) -> int:
    """Parse an integer and enforce a lower bound."""
    try:
        number = int(str(value).strip())
    except (TypeError, ValueError) as exc:
        raise DataContractError(f"{field} must be an integer; got {value!r}") from exc
    if number < minimum:
        raise DataContractError(f"{field} must be >= {minimum}; got {number}")
    return number


def parse_float(value: object, field: str, minimum: float | None = None, maximum: float | None = None) -> float:
    """Parse a finite float and enforce optional bounds."""
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError) as exc:
        raise DataContractError(f"{field} must be numeric; got {value!r}") from exc
    if not math.isfinite(number):
        raise DataContractError(f"{field} must be finite")
    if minimum is not None and number < minimum:
        raise DataContractError(f"{field} must be >= {minimum}; got {number}")
    if maximum is not None and number > maximum:
        raise DataContractError(f"{field} must be <= {maximum}; got {number}")
    return number


def file_sha256(path: str | Path) -> str:
    """Return the SHA-256 digest of a file without loading it all into memory."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
