import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from analysis import frequencies, stats, subsets  # noqa: E402
from analysis.db import CSV_PATH, POPULATIONS, connect  # noqa: E402
from load_data import build_database  # noqa: E402

HEADER = (
    "project,subject,condition,age,sex,treatment,response,sample,sample_type,"
    "time_from_treatment_start,b_cell,cd8_t_cell,cd4_t_cell,nk_cell,monocyte\n"
)


@pytest.fixture(scope="module")
def full_db(tmp_path_factory):
    path = tmp_path_factory.mktemp("db") / "full.db"
    counts = build_database(CSV_PATH, path)
    conn = connect(path)
    yield conn, counts
    conn.close()


@pytest.fixture(scope="module")
def csv_df():
    return pd.read_csv(CSV_PATH)


def _tiny_db(tmp_path, body: str) -> sqlite3.Connection:
    csv_path = tmp_path / "tiny.csv"
    csv_path.write_text(HEADER + body)
    db_path = tmp_path / "tiny.db"
    build_database(csv_path, db_path)
    return connect(db_path)


def test_loads_every_row(full_db, csv_df):
    _, counts = full_db
    assert counts["samples"] == len(csv_df) == 10_500
    assert counts["cell_counts"] == len(csv_df) * 5 == 52_500
    assert counts["subjects"] == csv_df["subject"].nunique()
    assert counts["projects"] == csv_df["project"].nunique()


def test_blank_response_stored_as_null(full_db, csv_df):
    conn, _ = full_db
    nulls = conn.execute("SELECT COUNT(*) FROM subjects WHERE response IS NULL").fetchone()[0]
    expected = csv_df.loc[csv_df["response"].isna(), "subject"].nunique()
    assert nulls == expected > 0


def test_conflicting_subject_metadata_is_rejected(tmp_path):
    body = (
        "prj1,s1,melanoma,50,M,miraclib,yes,a,PBMC,0,1,1,1,1,1\n"
        "prj1,s1,melanoma,50,F,miraclib,yes,b,PBMC,7,1,1,1,1,1\n"
    )
    with pytest.raises(ValueError, match="conflicting"):
        _tiny_db(tmp_path, body)


def test_frequency_table_shape_and_totals(full_db, csv_df):
    conn, _ = full_db
    freq = frequencies.frequency_table(conn)
    assert list(freq.columns) == ["sample", "total_count", "population", "count", "percentage"]
    assert len(freq) == 52_500
    assert set(freq["population"]) == set(POPULATIONS)
    sums = freq.groupby("sample")["percentage"].sum()
    assert np.allclose(sums, 100.0)
    row = csv_df.iloc[0]
    expected_total = int(row[POPULATIONS].sum())
    first = freq[freq["sample"] == row["sample"]]
    assert (first["total_count"] == expected_total).all()
    b = first.loc[first["population"] == "b_cell", "percentage"].item()
    assert b == pytest.approx(100 * row["b_cell"] / expected_total)


def test_frequency_values_on_small_input(tmp_path):
    conn = _tiny_db(tmp_path, "prj1,s1,melanoma,50,M,miraclib,yes,a,PBMC,0,10,20,30,40,0\n")
    freq = frequencies.frequency_table(conn)
    assert freq["population"].tolist() == POPULATIONS
    assert freq["total_count"].unique().tolist() == [100]
    assert freq["percentage"].tolist() == pytest.approx([10, 20, 30, 40, 0])


def test_benjamini_hochberg_matches_known_values():
    q = stats.benjamini_hochberg([0.01, 0.04, 0.03, 0.20, 0.50])
    assert q == pytest.approx([0.05, 0.2 / 3, 0.2 / 3, 0.25, 0.50])


def test_compare_flags_a_clear_difference():
    rng = np.random.default_rng(0)
    rows = []
    for i in range(40):
        response = "yes" if i < 20 else "no"
        for pop in POPULATIONS:
            value = rng.normal(30 if (pop == "b_cell" and response == "yes") else 20, 1)
            rows.append({"subject": f"s{i}", "response": response, "population": pop, "percentage": value})
    result = stats.compare(pd.DataFrame(rows)).set_index("population")
    assert result.loc["b_cell", "significant"]
    assert result.loc["b_cell", "r"] == pytest.approx(1.0)
    assert not result.drop(index="b_cell")["significant"].any()


def test_responder_stats_cover_all_populations(full_db, csv_df):
    conn, _ = full_db
    resp = stats.responder_frame(conn)
    expected = csv_df[
        (csv_df["condition"] == "melanoma")
        & (csv_df["treatment"] == "miraclib")
        & (csv_df["sample_type"] == "PBMC")
        & csv_df["response"].isin(["yes", "no"])
    ]
    assert len(resp) == len(expected) * 5
    result = stats.compare(resp)
    assert result["population"].tolist() == POPULATIONS
    for col in ["U", "p", "q", "r", "p_subject"]:
        assert result[col].notna().all()


def test_baseline_subset_matches_pandas(full_db, csv_df):
    conn, _ = full_db
    base = csv_df[
        (csv_df["condition"] == "melanoma")
        & (csv_df["treatment"] == "miraclib")
        & (csv_df["sample_type"] == "PBMC")
        & (csv_df["time_from_treatment_start"] == 0)
    ]
    assert len(subsets.baseline_samples(conn)) == len(base)
    by_project = subsets.by_project(conn).set_index("project")["samples"].to_dict()
    assert by_project == base.groupby("project").size().to_dict()

    subj = base.drop_duplicates("subject")
    by_response = subsets.by_response(conn).set_index("response")["subjects"].to_dict()
    assert by_response.get("responder", 0) == (subj["response"] == "yes").sum()
    assert by_response.get("non-responder", 0) == (subj["response"] == "no").sum()
    by_sex = subsets.by_sex(conn).set_index("sex")["subjects"].to_dict()
    assert by_sex.get("male", 0) == (subj["sex"] == "M").sum()
    assert by_sex.get("female", 0) == (subj["sex"] == "F").sum()


def test_male_responder_bcell_mean(full_db, csv_df):
    conn, _ = full_db
    sel = csv_df[
        (csv_df["condition"] == "melanoma")
        & (csv_df["sex"] == "M")
        & (csv_df["response"] == "yes")
        & (csv_df["time_from_treatment_start"] == 0)
    ]
    value = subsets.male_melanoma_responder_bcell_mean(conn)
    assert value == f"{sel['b_cell'].mean():.2f}"
    assert len(value.split(".")[1]) == 2


def test_rebuild_replaces_old_database_and_leaves_no_temp_files(tmp_path):
    db_path = tmp_path / "cell_counts.db"
    db_path.write_text("stale")
    counts = build_database(CSV_PATH, db_path)
    assert counts["samples"] == 10_500
    conn = connect(db_path)
    assert conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0] == 10_500
    conn.close()
    assert [p.name for p in tmp_path.iterdir()] == ["cell_counts.db"]


def test_failed_build_keeps_old_database(tmp_path):
    db_path = tmp_path / "cell_counts.db"
    build_database(CSV_PATH, db_path)
    bad_csv = tmp_path / "bad.csv"
    bad_csv.write_text(HEADER + "prj1,s1,melanoma,50,M,miraclib,yes,a,PBMC,0,x,1,1,1,1\n")
    with pytest.raises(ValueError):
        build_database(bad_csv, db_path)
    conn = connect(db_path)
    assert conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0] == 10_500
    conn.close()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["bad.csv", "cell_counts.db"]


def test_query_scratchpad_runs_default_sql(full_db, tmp_path):
    import query

    df = query.run_query(db_path=tmp_path / "fresh.db")  # builds the db first
    assert len(df) == 20
    assert {"sample_id", "condition", "population", "count"} <= set(df.columns)


def test_query_scratchpad_documents_every_column(full_db):
    import query

    conn, _ = full_db
    doc = query.__doc__
    tables = [r[0] for r in conn.execute(
        "SELECT name FROM sqlite_master WHERE type = 'table'")]
    assert set(tables) == {"projects", "subjects", "samples", "populations", "cell_counts"}
    for table in tables:
        assert f"\n  {table} " in doc, table
        for _, col, col_type, *_ in conn.execute(f"PRAGMA table_info({table})"):
            line = next((l for l in doc.splitlines() if l.split()[:1] == [col]), None)
            assert line is not None, f"{table}.{col} missing"
            assert col_type in line, f"{table}.{col} should say {col_type}"
