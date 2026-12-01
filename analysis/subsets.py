"""Part 4: baseline subset queries."""

from __future__ import annotations

import sqlite3

import pandas as pd

from analysis.db import read_sql

# Melanoma PBMC samples at baseline from miraclib-treated subjects.
BASELINE_FILTER = """
FROM samples s
JOIN subjects sub ON sub.subject_id = s.subject_id
WHERE sub.condition = 'melanoma'
  AND sub.treatment = 'miraclib'
  AND s.sample_type = 'PBMC'
  AND s.time_from_treatment_start = 0
"""


def baseline_samples(conn: sqlite3.Connection) -> pd.DataFrame:
    return read_sql(
        conn,
        "SELECT s.sample_id, s.subject_id, sub.project_id, sub.response, sub.sex,"
        " s.sample_type, s.time_from_treatment_start"
        + BASELINE_FILTER
        + " ORDER BY s.sample_id",
    )


def by_project(conn: sqlite3.Connection) -> pd.DataFrame:
    """Number of baseline samples in each project."""
    return read_sql(
        conn,
        "SELECT sub.project_id AS project, COUNT(*) AS samples"
        + BASELINE_FILTER
        + " GROUP BY sub.project_id ORDER BY sub.project_id",
    )


def by_response(conn: sqlite3.Connection) -> pd.DataFrame:
    """Number of distinct baseline subjects by response."""
    return read_sql(
        conn,
        "SELECT CASE sub.response WHEN 'yes' THEN 'responder' WHEN 'no' THEN 'non-responder'"
        " ELSE 'unknown' END AS response, COUNT(DISTINCT s.subject_id) AS subjects"
        + BASELINE_FILTER
        + " GROUP BY sub.response ORDER BY sub.response DESC",
    )


def by_sex(conn: sqlite3.Connection) -> pd.DataFrame:
    """Number of distinct baseline subjects by sex."""
    return read_sql(
        conn,
        "SELECT CASE sub.sex WHEN 'M' THEN 'male' WHEN 'F' THEN 'female' ELSE 'unknown' END AS sex,"
        " COUNT(DISTINCT s.subject_id) AS subjects"
        + BASELINE_FILTER
        + " GROUP BY sub.sex ORDER BY sub.sex DESC",
    )


MALE_RESPONDER_BCELL_SQL = """
SELECT AVG(c.count)
FROM cell_counts c
JOIN samples s ON s.sample_id = c.sample_id
JOIN subjects sub ON sub.subject_id = s.subject_id
WHERE c.population = 'b_cell'
  AND sub.condition = 'melanoma'
  AND sub.sex = 'M'
  AND sub.response = 'yes'
  AND s.time_from_treatment_start = 0
"""


def male_melanoma_responder_bcell_mean(conn: sqlite3.Connection) -> str:
    """Mean B cell count for male melanoma responders at time 0, any sample type or treatment.

    Returns "n/a" when no sample matches.
    """
    value = conn.execute(MALE_RESPONDER_BCELL_SQL).fetchone()[0]
    return "n/a" if value is None else f"{value:.2f}"
