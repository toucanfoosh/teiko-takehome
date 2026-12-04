"""Mock-data tests for load_data.build_database: odd CSVs and failure handling."""

from unittest import mock

import pytest
from conftest import COLUMNS, build_mock_db, row, write_csv

from analysis.db import POPULATIONS, connect
from load_data import build_database


def _files(directory):
    return sorted(p.name for p in directory.iterdir())


def _assert_names_row(excinfo, line: int, sample: str, column: str):
    message = str(excinfo.value)
    assert f"line {line}" in message, message
    assert sample in message, message
    assert column in message, message


def test_mock_rows_load_with_expected_values(mock_db):
    conn = mock_db([
        row(subject="s1", sample="a", age=61, time_from_treatment_start=7, b_cell=12),
        row(subject="s1", sample="b", age=61),
        row(subject="s2", sample="c", project="prj2", sex="F", response="no"),
    ])
    counts = {t: conn.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
              for t in ["projects", "subjects", "samples", "populations", "cell_counts"]}
    assert counts == {"projects": 2, "subjects": 2, "samples": 3, "populations": 5, "cell_counts": 15}
    assert conn.execute("SELECT age FROM subjects WHERE subject_id = 's1'").fetchone() == (61,)
    assert conn.execute(
        "SELECT time_from_treatment_start FROM samples WHERE sample_id = 'a'").fetchone() == (7,)
    assert conn.execute(
        "SELECT count FROM cell_counts WHERE sample_id = 'a' AND population = 'b_cell'").fetchone() == (12,)


def test_blank_optional_fields_become_null(mock_db):
    conn = mock_db([row(age="", sex="", response="", time_from_treatment_start="")])
    assert conn.execute("SELECT age, sex, response FROM subjects").fetchone() == (None, None, None)
    assert conn.execute("SELECT time_from_treatment_start FROM samples").fetchone() == (None,)


def test_surrounding_whitespace_is_stripped(mock_db):
    conn = mock_db([row(subject=" s1 ", sample=" a ", response=" yes ", sex=" F ", b_cell=" 7 ")])
    assert conn.execute("SELECT subject_id, sex, response FROM subjects").fetchone() == ("s1", "F", "yes")
    assert conn.execute(
        "SELECT count FROM cell_counts WHERE sample_id = 'a' AND population = 'b_cell'").fetchone() == (7,)


def test_extra_and_reordered_columns_load(mock_db):
    columns = list(reversed(COLUMNS)) + ["notes"]
    conn = mock_db([row(sample="a", b_cell=42) | {"notes": "ignored"}], columns=columns)
    assert conn.execute(
        "SELECT count FROM cell_counts WHERE sample_id = 'a' AND population = 'b_cell'").fetchone() == (42,)


def test_missing_column_is_named(tmp_path):
    columns = [c for c in COLUMNS if c != "monocyte"]
    with pytest.raises(ValueError, match="monocyte"):
        build_mock_db(tmp_path, [row()], columns=columns)
    assert _files(tmp_path) == ["mock.csv"]


def test_header_only_csv_builds_empty_database(mock_db):
    conn = mock_db([])
    assert conn.execute("SELECT COUNT(*) FROM samples").fetchone() == (0,)
    assert conn.execute("SELECT COUNT(*) FROM cell_counts").fetchone() == (0,)
    assert conn.execute("SELECT COUNT(*) FROM populations").fetchone() == (len(POPULATIONS),)


def test_zero_byte_csv_is_rejected(tmp_path):
    csv_path = tmp_path / "empty.csv"
    csv_path.write_text("")
    with pytest.raises(ValueError, match="missing columns"):
        build_database(csv_path, tmp_path / "out.db")
    assert _files(tmp_path) == ["empty.csv"]


def test_repeated_subject_rows_store_one_subject(mock_db):
    conn = mock_db([row(subject="s1", time_from_treatment_start=t) for t in (0, 7, 14)])
    assert conn.execute("SELECT COUNT(*) FROM subjects").fetchone() == (1,)
    assert conn.execute("SELECT COUNT(*) FROM samples").fetchone() == (3,)


def test_utf8_bom_header_loads(mock_db):
    conn = mock_db([row(project="prj9")], encoding="utf-8-sig")
    assert conn.execute("SELECT project_id FROM projects").fetchall() == [("prj9",)]


@pytest.mark.parametrize(
    "column, value, table, stored",
    [
        ("response", "Yes", "subjects", "yes"),
        ("response", "NO", "subjects", "no"),
        ("sex", "m", "subjects", "M"),
        ("condition", "Melanoma", "subjects", "melanoma"),
        ("treatment", "Miraclib", "subjects", "miraclib"),
        ("sample_type", "pbmc", "samples", "PBMC"),
    ],
)
def test_category_casing_is_normalized(mock_db, column, value, table, stored):
    conn = mock_db([row(**{column: value})])
    assert conn.execute(f"SELECT {column} FROM {table}").fetchone() == (stored,)


def test_same_subject_with_mixed_casing_is_not_a_conflict(mock_db):
    conn = mock_db([row(subject="s1", response="Yes"), row(subject="s1", response="yes")])
    assert conn.execute("SELECT response FROM subjects").fetchall() == [("yes",)]


@pytest.mark.parametrize("column, value", [("response", "maybe"), ("sex", "X")])
def test_out_of_set_category_names_the_row(tmp_path, column, value):
    rows = [row(sample="ok"), row(sample="bad", **{column: value})]
    with pytest.raises(ValueError) as excinfo:
        build_mock_db(tmp_path, rows)
    _assert_names_row(excinfo, line=3, sample="bad", column=column)


def test_duplicate_sample_id_names_the_row(tmp_path):
    rows = [row(sample="dup", subject="s1"), row(sample="dup", subject="s2")]
    with pytest.raises(ValueError) as excinfo:
        build_mock_db(tmp_path, rows)
    _assert_names_row(excinfo, line=3, sample="dup", column="sample")


@pytest.mark.parametrize("value", ["x", "", "-5", "1.5"])
def test_bad_count_names_the_row(tmp_path, value):
    rows = [row(sample="ok"), row(sample="bad", nk_cell=value)]
    with pytest.raises(ValueError) as excinfo:
        build_mock_db(tmp_path, rows)
    _assert_names_row(excinfo, line=3, sample="bad", column="nk_cell")


@pytest.mark.parametrize("column", ["age", "time_from_treatment_start"])
def test_bad_number_field_names_the_row(tmp_path, column):
    rows = [row(sample="ok"), row(sample="bad", subject="s2", **{column: "abc"})]
    with pytest.raises(ValueError) as excinfo:
        build_mock_db(tmp_path, rows)
    _assert_names_row(excinfo, line=3, sample="bad", column=column)


@pytest.mark.parametrize("column", ["project", "subject", "condition", "treatment", "sample", "sample_type"])
def test_blank_required_field_is_rejected(tmp_path, column):
    rows = [row(sample="ok"), row(**{"sample": "bad", "subject": "s2", column: ""})]
    with pytest.raises(ValueError) as excinfo:
        build_mock_db(tmp_path, rows)
    sample ="line 3" if column == "sample" else "bad"
    _assert_names_row(excinfo, line=3, sample=sample, column=column)


@pytest.mark.parametrize("bad", [{"nk_cell": "x"}, {"nk_cell": "-5"}, {"response": "maybe"}])
def test_failed_load_leaves_no_files(tmp_path, bad):
    with pytest.raises(Exception):
        build_mock_db(tmp_path, [row(**bad)])
    assert _files(tmp_path) == ["mock.csv"]


def test_temp_file_removed_when_replace_fails(tmp_path):
    db_path = build_mock_db(tmp_path, [row(sample="old")])
    csv_path = write_csv(tmp_path / "new.csv", [row(sample="new")])
    with mock.patch("load_data.os.replace", side_effect=OSError("disk full")):
        with pytest.raises(OSError, match="disk full"):
            build_database(csv_path, db_path)
    assert _files(tmp_path) == ["mock.csv", "mock.db", "new.csv"]
    conn = connect(db_path)
    assert conn.execute("SELECT sample_id FROM samples").fetchall() == [("old",)]
    conn.close()
