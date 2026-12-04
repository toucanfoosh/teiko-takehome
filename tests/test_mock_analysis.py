"""Mock-data tests for the Part 2 to 4 analysis code, with hand-computed expectations."""

import numpy as np
import pandas as pd
import pytest
from conftest import responder_cohort, row
from scipy.stats import mannwhitneyu

from analysis import frequencies, stats, subsets
from analysis.db import POPULATIONS


def _counts(*values):
    return dict(zip(POPULATIONS, values))


def _frame(groups: dict) -> pd.DataFrame:
    """compare() input from {response: [percentage, ...]}, same values for every population."""
    rows = []
    for response, values in groups.items():
        for i, value in enumerate(values):
            for pop in POPULATIONS:
                rows.append({"subject": f"{response}{i}", "response": response,
                             "population": pop, "percentage": value})
    return pd.DataFrame(rows, columns=["subject", "response", "population", "percentage"])


# Part 2: frequencies

def test_frequencies_match_hand_computed_values(mock_db):
    conn = mock_db([
        row(sample="b", **_counts(1, 1, 1, 1, 4)),
        row(sample="a", **_counts(10, 20, 30, 40, 0)),
    ])
    freq = frequencies.frequency_table(conn)
    assert freq["sample"].tolist() == ["a"] * 5 + ["b"] * 5
    assert freq["population"].tolist() == POPULATIONS * 2
    assert freq["total_count"].tolist() == [100] * 5 + [8] * 5
    assert freq["count"].tolist() == [10, 20, 30, 40, 0, 1, 1, 1, 1, 4]
    assert freq["percentage"].tolist() == pytest.approx([10, 20, 30, 40, 0, 12.5, 12.5, 12.5, 12.5, 50])


def test_zero_total_sample_keeps_rows_with_null_percentage(mock_db):
    conn = mock_db([row(sample="empty", **_counts(0, 0, 0, 0, 0)), row(sample="full")])
    freq = frequencies.frequency_table(conn)
    empty = freq[freq["sample"] == "empty"]
    assert len(empty) == 5
    assert (empty["total_count"] == 0).all()
    assert empty["percentage"].isna().all()
    assert freq.loc[freq["sample"] == "full", "percentage"].sum() == pytest.approx(100)


def test_frequency_table_on_empty_database(mock_db):
    freq = frequencies.frequency_table(mock_db([]))
    assert freq.empty
    assert list(freq.columns) == ["sample", "total_count", "population", "count", "percentage"]


# Part 3: Benjamini-Hochberg

def test_benjamini_hochberg_properties():
    rng = np.random.default_rng(1)
    p = rng.uniform(size=50)
    q = stats.benjamini_hochberg(p)
    assert (q >= p).all()
    assert (q <= 1).all()
    order = np.argsort(p)
    assert (np.diff(q[order]) >= -1e-12).all()


def test_benjamini_hochberg_edge_inputs():
    assert stats.benjamini_hochberg([]).size == 0
    assert stats.benjamini_hochberg([0.03]).tolist() == [0.03]
    assert stats.benjamini_hochberg([0.02, 0.02]).tolist() == [0.02, 0.02]
    assert stats.benjamini_hochberg([0.9, 0.95, 1.0]).tolist() == pytest.approx([1.0, 1.0, 1.0])


# Part 3: compare()

def test_compare_with_one_group_only_is_not_significant():
    result = stats.compare(_frame({"yes": [10, 20, 30]}))
    assert result["population"].tolist() == POPULATIONS
    assert (result["n_responders"] == 3).all()
    assert (result["n_non_responders"] == 0).all()
    assert result[["U", "p", "r", "p_subject", "median_non_responders"]].isna().all().all()
    assert (result["q"] == 1.0).all()
    assert not result["significant"].any()


def test_compare_on_empty_frame_returns_a_row_per_population():
    result = stats.compare(_frame({}))
    assert result["population"].tolist() == POPULATIONS
    assert (result[["n_responders", "n_non_responders"]] == 0).all().all()
    assert not result["significant"].any()


def test_compare_with_all_values_tied():
    result = stats.compare(_frame({"yes": [25.0] * 6, "no": [25.0] * 6}))
    assert (result["U"] == 18).all()
    assert (result["r"] == 0).all()
    assert (result["median_diff"] == 0).all()
    assert not result["significant"].any()


def test_compare_with_one_sample_per_group():
    result = stats.compare(_frame({"yes": [40.0], "no": [10.0]}))
    assert (result["p"] == 1.0).all()
    assert (result["r"] == 1.0).all()
    assert (result["median_diff"] == 30.0).all()
    assert not result["significant"].any()


def test_compare_p_subject_uses_subject_means():
    rows = []
    values = {"yes": [[30, 31, 32], [33, 34, 35], [36, 37, 38]],
              "no": [[10, 50, 11], [12, 13, 14], [15, 16, 60]]}
    for response, subjects in values.items():
        for i, series in enumerate(subjects):
            for value in series:
                rows.append({"subject": f"{response}{i}", "response": response,
                             "population": "b_cell", "percentage": value})
    result = stats.compare(pd.DataFrame(rows)).set_index("population")
    assert result.loc["b_cell", "n_responders"] == 9
    assert result.loc["b_cell", "n_non_responders"] == 9
    expected = mannwhitneyu([31, 34, 37], [np.mean(s) for s in values["no"]], alternative="two-sided")
    assert result.loc["b_cell", "p_subject"] == pytest.approx(expected.pvalue)
    sample_level = mannwhitneyu(sum(values["yes"], []), sum(values["no"], []), alternative="two-sided")
    assert result.loc["b_cell", "p"] == pytest.approx(sample_level.pvalue)


def test_compare_drops_nan_percentages():
    clean = _frame({"yes": [40, 41, 42, 43, 44], "no": [10, 11, 12, 13, 14]})
    with_nan = pd.concat([clean, _frame({"yes": [np.nan]}).assign(subject="nan0")], ignore_index=True)
    expected = stats.compare(clean)
    result = stats.compare(with_nan)
    pd.testing.assert_series_equal(result["n_responders"], expected["n_responders"])
    pd.testing.assert_series_equal(result["p"], expected["p"])
    assert result["significant"].all()


# Part 3: responder_frame() and compare() end to end

def _noise_rows():
    """Rows that must stay out of the melanoma, miraclib, PBMC responder set."""
    return [
        row(subject="x1", condition="carcinoma", response="yes"),
        row(subject="x2", treatment="phauximab", response="no"),
        row(subject="x3", sample_type="WB", response="yes"),
        row(subject="x4", response=""),
    ]


def test_planted_differences_are_found_end_to_end(mock_db):
    conn = mock_db(responder_cohort() + _noise_rows())
    resp = stats.responder_frame(conn)
    assert len(resp) == 20 * 5
    assert set(resp["subject"]) == {f"{g}{i}" for g in ("yes", "no") for i in range(10)}

    result = stats.compare(resp).set_index("population")
    assert (result["n_responders"] == 10).all()
    assert (result["n_non_responders"] == 10).all()
    assert result.index[result["significant"]].tolist() == ["cd4_t_cell", "nk_cell"]
    assert result.loc["cd4_t_cell", "r"] == pytest.approx(1.0)
    assert result.loc["nk_cell", "r"] == pytest.approx(-1.0)
    assert result.loc["cd4_t_cell", "median_diff"] == pytest.approx(10.0)
    assert result.loc["nk_cell", "median_diff"] == pytest.approx(-10.0)
    for pop in ["b_cell", "cd8_t_cell", "monocyte"]:
        assert result.loc[pop, "r"] == pytest.approx(0.0)
        assert result.loc[pop, "q"] == pytest.approx(1.0)


def test_responder_frame_timepoint_filter(mock_db):
    rows = [row(subject=f"s{i}", response="yes" if i % 2 else "no", time_from_treatment_start=t)
            for i in range(4) for t in (0, 7, 14)]
    conn = mock_db(rows)
    assert len(stats.responder_frame(conn)) == 12 * 5
    for t in (0, 7, 14):
        frame = stats.responder_frame(conn, timepoint=t)
        assert len(frame) == 4 * 5
        assert set(frame["time"]) == {t}
    assert stats.responder_frame(conn, timepoint=99).empty


# Part 4: baseline subsets

def _baseline_cohort():
    base = {"condition": "melanoma", "treatment": "miraclib", "sample_type": "PBMC",
            "time_from_treatment_start": 0}
    return [
        row(**base, subject="a", project="prj1", response="yes", sex="M"),
        row(**base, subject="a", project="prj1", response="yes", sex="M"),  # second baseline sample
        row(**base, subject="b", project="prj1", response="no", sex="F"),
        row(**base, subject="c", project="prj2", response="", sex="F"),
        row(**base, subject="d", project="prj2", response="no", sex=""),
        row(**{**base, "time_from_treatment_start": 7}, subject="a", project="prj1", response="yes"),
        row(**{**base, "sample_type": "WB"}, subject="e", project="prj3", response="yes"),
        row(**{**base, "condition": "carcinoma"}, subject="f", project="prj3", response="yes"),
        row(**{**base, "treatment": "phauximab"}, subject="g", project="prj3", response="yes"),
    ]


def test_baseline_subset_counts_on_designed_cohort(mock_db):
    conn = mock_db(_baseline_cohort())
    samples = subsets.baseline_samples(conn)
    assert len(samples) == 5
    assert sorted(samples["subject_id"].unique()) == ["a", "b", "c", "d"]
    assert subsets.by_project(conn).to_dict("records") == [
        {"project": "prj1", "samples": 3},
        {"project": "prj2", "samples": 2},
    ]
    assert subsets.by_response(conn).to_dict("records") == [
        {"response": "responder", "subjects": 1},
        {"response": "non-responder", "subjects": 2},
        {"response": "unknown", "subjects": 1},
    ]
    assert subsets.by_sex(conn).to_dict("records") == [
        {"sex": "male", "subjects": 1},
        {"sex": "female", "subjects": 2},
        {"sex": "unknown", "subjects": 1},
    ]


def test_male_responder_bcell_mean_hand_computed(mock_db):
    conn = mock_db([
        row(subject="m1", b_cell=100),
        row(subject="m2", b_cell=203, sample_type="WB", treatment="phauximab"),
        row(subject="m3", b_cell=50, project="prj2"),
        row(subject="m1", b_cell=9999, time_from_treatment_start=7),
        row(subject="f1", b_cell=9999, sex="F"),
        row(subject="n1", b_cell=9999, response="no"),
        row(subject="c1", b_cell=9999, condition="carcinoma"),
        row(subject="u1", b_cell=9999, response=""),
    ])
    assert subsets.male_melanoma_responder_bcell_mean(conn) == "117.67"


def test_male_responder_bcell_mean_with_no_match(mock_db):
    conn = mock_db([row(sex="F")])
    assert subsets.male_melanoma_responder_bcell_mean(conn) == "n/a"


def test_mixed_case_rows_count_in_baseline_subset(mock_db):
    conn = mock_db([
        row(subject="a"),
        row(subject="b", condition="Melanoma", treatment="MIRACLIB", sample_type="pbmc"),
    ])
    assert len(subsets.baseline_samples(conn)) == 2
