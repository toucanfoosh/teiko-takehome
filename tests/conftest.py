"""Shared mock-data helpers: a CSV row builder and a mock database fixture."""

import csv
import itertools
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from analysis.db import POPULATIONS, connect  # noqa: E402
from load_data import build_database  # noqa: E402

COLUMNS = [
    "project", "subject", "condition", "age", "sex", "treatment", "response",
    "sample", "sample_type", "time_from_treatment_start", *POPULATIONS,
]

DEFAULT_COUNTS = dict(zip(POPULATIONS, [100, 200, 300, 250, 150]))

_sample_ids = itertools.count(1)


def row(**overrides) -> dict:
    """One CSV row with valid defaults; every sample gets a fresh id unless given one."""
    base = {
        "project": "prj1",
        "subject": "s1",
        "condition": "melanoma",
        "age": 50,
        "sex": "M",
        "treatment": "miraclib",
        "response": "yes",
        "sample": f"mock{next(_sample_ids)}",
        "sample_type": "PBMC",
        "time_from_treatment_start": 0,
        **DEFAULT_COUNTS,
    }
    unknown = set(overrides) - set(base)
    if unknown:
        raise KeyError(f"row() got unknown columns: {sorted(unknown)}")
    base.update(overrides)
    return base


def write_csv(path: Path, rows, columns=COLUMNS, encoding="utf-8") -> Path:
    """Write rows as a CSV; None becomes a blank cell."""
    with open(path, "w", newline="", encoding=encoding) as f:
        writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: "" if v is None else v for k, v in r.items()})
    return path


def build_mock_db(directory: Path, rows, name="mock", **csv_kwargs) -> Path:
    """Write rows to <name>.csv, build <name>.db next to it and return the db path."""
    csv_path = write_csv(directory / f"{name}.csv", rows, **csv_kwargs)
    db_path = directory / f"{name}.db"
    build_database(csv_path, db_path)
    return db_path


def responder_cohort(n_per_group: int = 10) -> list[dict]:
    """Melanoma, miraclib, PBMC cohort with cd4 planted high and nk planted low in responders.

    Every sample totals 1,000 cells. b_cell, cd8_t_cell and monocyte follow the same
    pattern in both groups, so only cd4_t_cell and nk_cell should differ.
    """
    rows = []
    for group, response in enumerate(["yes", "no"]):
        for i in range(n_per_group):
            cd4 = (300 if response == "yes" else 200) + i
            rows.append(row(
                subject=f"{response}{i}",
                response=response,
                sex="M" if i % 2 else "F",
                project="prj1" if i < n_per_group // 2 else "prj2",
                b_cell=100 + 5 * i,
                cd8_t_cell=200 - 5 * i,
                cd4_t_cell=cd4,
                nk_cell=500 - cd4,
                monocyte=200,
            ))
    return rows


@pytest.fixture
def mock_db(tmp_path):
    """Factory: mock_db(rows) builds a database from mock rows and returns an open connection."""
    conns = []

    def build(rows, **csv_kwargs):
        db_path = build_mock_db(tmp_path, rows, name=f"mock{len(conns)}", **csv_kwargs)
        conn = connect(db_path)
        conns.append(conn)
        return conn

    yield build
    for conn in conns:
        conn.close()
