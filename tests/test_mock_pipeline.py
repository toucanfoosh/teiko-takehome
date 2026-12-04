"""Mock-data tests for run_pipeline.main() end to end."""

import pandas as pd
import pytest
from conftest import build_mock_db, responder_cohort, row

import run_pipeline
from analysis.db import POPULATIONS, connect

OUTPUTS = [
    "baseline_by_project.csv",
    "baseline_by_response.csv",
    "baseline_by_sex.csv",
    "frequency_table.csv",
    "responder_boxplots.png",
    "responder_stats.csv",
    "summary.md",
]


@pytest.fixture
def run_on(tmp_path, monkeypatch):
    """run_on(rows) builds a mock db, points the pipeline at it and returns the output dir."""
    out = tmp_path / "outputs"
    monkeypatch.setattr(run_pipeline, "OUTPUT_DIR", out)

    def run(rows):
        db_path = build_mock_db(tmp_path, rows)
        monkeypatch.setattr(run_pipeline, "connect", lambda: connect(db_path))
        assert run_pipeline.main() == 0
        return out

    return run


def test_pipeline_writes_every_output_on_mock_db(run_on, capsys):
    out = run_on(responder_cohort())
    assert sorted(p.name for p in out.iterdir()) == OUTPUTS
    assert (out / "responder_boxplots.png").read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"

    freq = pd.read_csv(out / "frequency_table.csv")
    assert len(freq) == 20 * len(POPULATIONS)

    result = pd.read_csv(out / "responder_stats.csv")
    assert result["population"].tolist() == POPULATIONS
    assert result.loc[result["significant"], "population"].tolist() == ["cd4_t_cell", "nk_cell"]

    by_project = pd.read_csv(out / "baseline_by_project.csv")
    assert by_project.to_dict("records") == [{"project": "prj1", "samples": 10},
                                             {"project": "prj2", "samples": 10}]

    summary = (out / "summary.md").read_text()
    assert "Significant after FDR: **cd4_t_cell, nk_cell**" in summary
    assert "at time 0: 20 samples" in summary
    assert "Average B cell count for melanoma male responders" in summary

    printed = capsys.readouterr().out
    assert "Baseline samples: 20" in printed
    assert "Wrote results to outputs/" in printed


def test_pipeline_rerun_gives_identical_tables(run_on):
    rows = responder_cohort()
    out = run_on(rows)
    first = {name: (out / name).read_bytes() for name in OUTPUTS if name.endswith((".csv", ".md"))}
    run_on(rows)
    second = {name: (out / name).read_bytes() for name in first}
    assert first == second


def test_pipeline_without_database_says_how_to_build_it(tmp_path, monkeypatch):
    monkeypatch.setattr(run_pipeline, "OUTPUT_DIR", tmp_path / "outputs")
    monkeypatch.setattr(run_pipeline, "connect", lambda: connect(tmp_path / "missing.db"))
    with pytest.raises(FileNotFoundError, match="make pipeline"):
        run_pipeline.main()
    assert list((tmp_path / "outputs").iterdir()) == []


@pytest.mark.parametrize(
    "rows",
    [
        pytest.param([row(subject="c1", condition="carcinoma"), row(subject="c2", sex="F")], id="no-matching-rows"),
        pytest.param([], id="empty-csv"),
    ],
)
def test_pipeline_runs_when_nothing_matches(run_on, rows):
    out = run_on(rows)
    assert sorted(p.name for p in out.iterdir()) == OUTPUTS
    summary = (out / "summary.md").read_text()
    assert "Significant after FDR: **none**" in summary
    assert "**n/a**" in summary
