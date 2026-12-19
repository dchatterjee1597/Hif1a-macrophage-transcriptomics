"""Journal and verify the bounded thesis consolidation; all writes stay in the repo."""

from pathlib import Path
from datetime import datetime, timezone
import csv, hashlib, json, os, subprocess, sys

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(
            csv.DictReader(
                stream, delimiter="\t" if Path(path).suffix == ".tsv" else ","
            )
        )


def write_rows(path, values, fields=None):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=fields or list(values[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(values)
