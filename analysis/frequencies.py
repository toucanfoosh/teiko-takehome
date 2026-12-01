"""Part 2: relative frequency of each population in each sample."""

from __future__ import annotations

import sqlite3

import pandas as pd

from analysis.db import read_sql

FREQUENCY_SQL = """
SELECT
    c.sample_id AS sample,
    SUM(c.count) OVER (PARTITION BY c.sample_id) AS total_count,
    c.population,
    c.count,
    100.0 * c.count / SUM(c.count) OVER (PARTITION BY c.sample_id) AS percentage
FROM cell_counts c
JOIN populations p ON p.name = c.population
ORDER BY c.sample_id, p.display_order
"""


def frequency_table(conn: sqlite3.Connection) -> pd.DataFrame:
    """One row per sample and population: sample, total_count, population, count, percentage."""
    return read_sql(conn, FREQUENCY_SQL)
