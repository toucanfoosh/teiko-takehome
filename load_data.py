"""Build cell_counts.db from cell-count.csv.

Usage: python load_data.py
"""

from __future__ import annotations

import csv
import os
import sqlite3
import sys
import tempfile
from pathlib import Path

from analysis.db import CSV_PATH, DB_PATH, POPULATIONS, SCHEMA_PATH

SUBJECT_FIELDS = ["project", "condition", "age", "sex", "treatment", "response"]
REQUIRED_FIELDS = ["project", "subject", "condition", "treatment", "sample", "sample_type"]
LOWERCASE_FIELDS = {"condition", "treatment", "response"}
UPPERCASE_FIELDS = {"sex", "sample_type"}
ALLOWED_VALUES = {"response": {"yes", "no"}, "sex": {"M", "F"}}


def read_rows(csv_path: Path) -> list[tuple[int, dict]]:
    """CSV rows paired with the line each one ends on. utf-8-sig drops an Excel BOM."""
    with open(csv_path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        missing = set(["subject", "sample", "sample_type", "time_from_treatment_start"]
                      + SUBJECT_FIELDS + POPULATIONS) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"cell-count.csv is missing columns: {sorted(missing)}")
        return [(reader.line_num, row) for row in reader]


def _int_or_error(value: str, fail) -> int:
    try:
        return int(value)
    except ValueError:
        fail(f"{value!r} is not a whole number")


def clean_row(line: int, raw: dict) -> dict:
    """Strip, normalize casing and type-check one CSV row; ValueError names the line and column."""
    row = {key: (raw.get(key) or "").strip() for key in
           ["subject", "sample", "sample_type", "time_from_treatment_start"] + SUBJECT_FIELDS + POPULATIONS}

    def fail(column: str, problem: str):
        sample = row["sample"] or "(blank)"
        raise ValueError(f"CSV line {line}, sample {sample}, column {column}: {problem}")

    for field in LOWERCASE_FIELDS:
        row[field] = row[field].lower()
    for field in UPPERCASE_FIELDS:
        row[field] = row[field].upper()
    for field in REQUIRED_FIELDS:
        if not row[field]:
            fail(field, "is blank")
    for field, allowed in ALLOWED_VALUES.items():
        if row[field] and row[field] not in allowed:
            fail(field, f"{row[field]!r} is not one of {sorted(allowed)}")
        row[field] = row[field] or None
    for field in ["age", "time_from_treatment_start"]:
        row[field] = _int_or_error(row[field], lambda p, f=field: fail(f, p)) if row[field] else None
    for pop in POPULATIONS:
        if not row[pop]:
            fail(pop, "count is blank")
        row[pop] = _int_or_error(row[pop], lambda p, f=pop: fail(f, p))
        if row[pop] < 0:
            fail(pop, f"count {row[pop]} is negative")
    return row


def build_database(csv_path: Path = CSV_PATH, db_path: Path = DB_PATH) -> dict:
    """Recreate the database from scratch and load every CSV row."""
    rows = []
    sample_lines: dict[str, int] = {}
    for line, raw in read_rows(csv_path):
        row = clean_row(line, raw)
        first = sample_lines.setdefault(row["sample"], line)
        if first != line:
            raise ValueError(
                f"CSV line {line}, sample {row['sample']}, column sample: duplicate of line {first}"
            )
        rows.append(row)

    subjects: dict[str, tuple] = {}
    for row in rows:
        record = tuple(row[field] for field in SUBJECT_FIELDS)
        previous = subjects.setdefault(row["subject"], record)
        if previous != record:
            raise ValueError(
                f"Subject {row['subject']} has conflicting metadata: {previous} vs {record}"
            )

    # Build into a temp file and swap it in, so a reader (another dashboard session)
    # never opens a half-built database.
    fd, tmp_name = tempfile.mkstemp(dir=db_path.parent, prefix=f".{db_path.name}.", suffix=".tmp")
    os.close(fd)
    tmp_path = Path(tmp_name)

    conn = sqlite3.connect(tmp_path)
    try:
        conn.executescript(SCHEMA_PATH.read_text())
        with conn:
            conn.executemany(
                "INSERT INTO projects (project_id) VALUES (?)",
                [(p,) for p in sorted({s[0] for s in subjects.values()})],
            )
            conn.executemany(
                "INSERT INTO subjects (subject_id, project_id, condition, age, sex, treatment, response)"
                " VALUES (?, ?, ?, ?, ?, ?, ?)",
                [(sid, *rec) for sid, rec in subjects.items()],
            )
            conn.executemany(
                "INSERT INTO populations (name, display_order) VALUES (?, ?)",
                [(name, i) for i, name in enumerate(POPULATIONS)],
            )
            conn.executemany(
                "INSERT INTO samples (sample_id, subject_id, sample_type, time_from_treatment_start)"
                " VALUES (?, ?, ?, ?)",
                [
                    (r["sample"], r["subject"], r["sample_type"], r["time_from_treatment_start"])
                    for r in rows
                ],
            )
            conn.executemany(
                "INSERT INTO cell_counts (sample_id, population, count) VALUES (?, ?, ?)",
                [(r["sample"], pop, r[pop]) for r in rows for pop in POPULATIONS],
            )
        counts = {
            table: conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
            for table in ["projects", "subjects", "samples", "populations", "cell_counts"]
        }
        conn.close()
        os.replace(tmp_path, db_path)
    except BaseException:
        conn.close()
        tmp_path.unlink(missing_ok=True)
        raise
    return counts


def main() -> int:
    counts = build_database()
    print(f"Built {DB_PATH.name}: " + ", ".join(f"{n:,} {t}" for t, n in counts.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
