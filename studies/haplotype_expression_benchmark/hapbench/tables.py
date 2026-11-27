"""Strict, dependency-free table I/O and provenance."""
import csv
import gzip
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path


def read_table(path, required=()):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    suffix = path.with_suffix("").suffix if path.suffix == ".gz" else path.suffix
    with opener(path, "rt", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="," if suffix == ".csv" else "\t")
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{path}: missing or duplicate header")
        missing = set(required) - set(reader.fieldnames)
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for line, row in enumerate(reader, 2):
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"{path}:{line}: malformed row")
            for key in required:
                if not row[key].strip():
                    raise ValueError(f"{path}:{line}: empty {key}")
            yield row


def write_table(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    fields = list(fields or (rows[0].keys() if rows else []))
    if not fields:
        raise ValueError(f"{path}: cannot write table without schema")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def number(value, name, low=None, high=None):
    result = float(value)
    if not math.isfinite(result) or (low is not None and result < low) or (high is not None and result > high):
        raise ValueError(f"{name}: invalid value {value!r}")
    return result


def integer(value, name, low=0):
    result = number(value, name, low)
    if result != int(result):
        raise ValueError(f"{name}: expected integer, got {value!r}")
    return int(result)


def unique(rows, keys, name):
    result = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        if key in result:
            raise ValueError(f"{name}: duplicate key {key}; resolve replicates explicitly")
        result[key] = row
    return result


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def new_output(path):
    path = Path(path)
    if path.exists() and any(path.iterdir()):
        raise ValueError(f"{path}: output directory must be empty (use a new run directory)")
    path.mkdir(parents=True, exist_ok=True)
    return path


def provenance(out, inputs, config, summary):
    files = sorted({str(Path(p).resolve()) for p in inputs})
    package = Path(__file__).parent
    record = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": [{"path": p, "sha256": digest(p)} for p in files],
        "code_sha256": {p.name: digest(p) for p in sorted(package.glob("*.py"))},
        "config": config, "summary": summary,
    }
    (Path(out) / "run.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
