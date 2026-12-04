"""Scratchpad for ad-hoc SQL against cell_counts.db.

Edit SQL below, then run:  python query.py

Schema (see schema.sql for the full DDL):

  projects        one row per project (3 rows)
    project_id    TEXT PK              e.g. 'prj1'

  subjects        one row per patient (3,500 rows)
    subject_id    TEXT PK              e.g. 'sbj000'
    project_id    TEXT -> projects.project_id
    condition     TEXT                 'melanoma' | 'carcinoma' | 'healthy'
    age           INTEGER              NULL if missing
    sex           TEXT                 'M' | 'F' | NULL
    treatment     TEXT                 'miraclib' | 'phauximab' | 'none'
    response      TEXT                 'yes' | 'no' | NULL when not reported

  samples         one row per biological sample (10,500 rows)
    sample_id                  TEXT PK      e.g. 'sample00000'
    subject_id                 TEXT -> subjects.subject_id
    sample_type                TEXT         'PBMC' | 'WB'
    time_from_treatment_start  INTEGER      0 | 7 | 14 (days), NULL if missing

  populations     the cell populations (5 rows)
    name           TEXT PK     b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte
    display_order  INTEGER     0-4, column order for reports

  cell_counts     long form, one row per sample and population (52,500 rows)
    sample_id   TEXT -> samples.sample_id     PK is (sample_id, population)
    population  TEXT -> populations.name
    count       INTEGER >= 0

Joins: cell_counts.sample_id -> samples.sample_id
       samples.subject_id    -> subjects.subject_id
       subjects.project_id   -> projects.project_id
"""

import sqlite3
from pathlib import Path

import pandas as pd

from analysis.db import DB_PATH

SQL = """
SELECT
    s.sample_id,
    sub.condition,
    sub.treatment,
    sub.response,
    s.sample_type,
    s.time_from_treatment_start,
    c.population,
    c.count
FROM cell_counts AS c
JOIN samples     AS s   ON s.sample_id = c.sample_id
JOIN subjects    AS sub ON sub.subject_id = s.subject_id
LIMIT 20
"""


def run_query(sql: str = SQL, db_path: Path = DB_PATH) -> pd.DataFrame:
    if not Path(db_path).exists():
        from load_data import build_database

        build_database(db_path=Path(db_path))

    conn = sqlite3.connect(db_path)
    try:
        return pd.read_sql_query(sql, conn)
    finally:
        conn.close()


if __name__ == "__main__":
    pd.set_option("display.max_rows", 200)
    pd.set_option("display.width", 200)
    df = run_query()
    print(df.to_string(index=False))
    print(f"\n{len(df)} rows")
