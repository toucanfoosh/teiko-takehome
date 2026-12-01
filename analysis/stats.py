"""Part 3: responders vs non-responders (melanoma, miraclib, PBMC)."""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from analysis.db import POPULATIONS, read_sql
from analysis.frequencies import FREQUENCY_SQL

ALPHA = 0.05

RESPONDER_SQL = f"""
WITH freq AS ({FREQUENCY_SQL})
SELECT f.sample, s.subject_id AS subject, s.time_from_treatment_start AS time,
       sub.response, f.population, f.percentage
FROM freq f
JOIN samples s ON s.sample_id = f.sample
JOIN subjects sub ON sub.subject_id = s.subject_id
WHERE sub.condition = 'melanoma'
  AND sub.treatment = 'miraclib'
  AND s.sample_type = 'PBMC'
  AND sub.response IN ('yes', 'no')
"""


def responder_frame(conn: sqlite3.Connection, timepoint: int | None = None) -> pd.DataFrame:
    """Population frequencies for melanoma miraclib PBMC samples with a known response."""
    sql = RESPONDER_SQL
    params: tuple = ()
    if timepoint is not None:
        sql += " AND s.time_from_treatment_start = ?"
        params = (timepoint,)
    return read_sql(conn, sql, params)


def benjamini_hochberg(p_values) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (q-values)."""
    p = np.asarray(p_values, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(ranked, 1.0)
    return q


def _mwu(responders: np.ndarray, non_responders: np.ndarray) -> tuple[float, float]:
    if len(responders) == 0 or len(non_responders) == 0:
        return float("nan"), float("nan")
    result = mannwhitneyu(responders, non_responders, alternative="two-sided")
    return float(result.statistic), float(result.pvalue)


def compare(df: pd.DataFrame) -> pd.DataFrame:
    """Two-sided Mann-Whitney U per population with BH FDR across populations.

    Primary test is at sample level. `p_subject` repeats the test on per-subject
    mean percentages so repeated timepoints cannot inflate the sample size.
    Samples with no cells (NULL percentage) are left out.
    """
    rows = []
    for pop in POPULATIONS:
        sub = df[df["population"] == pop].dropna(subset=["percentage"])
        yes = sub.loc[sub["response"] == "yes", "percentage"].to_numpy()
        no = sub.loc[sub["response"] == "no", "percentage"].to_numpy()
        u, p = _mwu(yes, no)
        n1, n2 = len(yes), len(no)
        # Rank-biserial correlation; positive means responders run higher.
        r = 2 * u / (n1 * n2) - 1 if n1 and n2 else float("nan")

        per_subject = sub.groupby(["subject", "response"], as_index=False)["percentage"].mean()
        _, p_subject = _mwu(
            per_subject.loc[per_subject["response"] == "yes", "percentage"].to_numpy(),
            per_subject.loc[per_subject["response"] == "no", "percentage"].to_numpy(),
        )

        med_yes = float(np.median(yes)) if n1 else float("nan")
        med_no = float(np.median(no)) if n2 else float("nan")
        rows.append(
            {
                "population": pop,
                "n_responders": n1,
                "n_non_responders": n2,
                "median_responders": med_yes,
                "median_non_responders": med_no,
                "median_diff": med_yes - med_no,
                "U": u,
                "p": p,
                "q": np.nan,
                "r": r,
                "p_subject": p_subject,
            }
        )
    out = pd.DataFrame(rows)
    out["q"] = benjamini_hochberg(out["p"].fillna(1.0))
    out["significant"] = out["q"] < ALPHA
    return out


def boxplot_png(df: pd.DataFrame, stats: pd.DataFrame, path: Path | str) -> None:
    """Five-panel boxplot of responders vs non-responders, q-value in each title."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"yes": "#1B7F79", "no": "#8C939B"}
    labels = {"yes": "Responders", "no": "Non-responders"}
    by_pop = stats.set_index("population")

    fig, axes = plt.subplots(1, len(POPULATIONS), figsize=(16, 4.6), sharey=False)
    for ax, pop in zip(axes, POPULATIONS):
        sub = df[df["population"] == pop].dropna(subset=["percentage"])
        data =[sub.loc[sub["response"] == key, "percentage"].to_numpy() for key in ("yes", "no")]
        box = ax.boxplot(
            data,
            patch_artist=True,
            widths=0.6,
            medianprops={"color": "#1E2A32", "linewidth": 1.5},
            flierprops={"marker": "o", "markersize": 2, "alpha": 0.4},
        )
        for patch, key in zip(box["boxes"], ("yes", "no")):
            patch.set_facecolor(colors[key])
            patch.set_alpha(0.75)
        ax.set_xticks([1, 2])
        ax.set_xticklabels([labels["yes"], labels["no"]])
        p, q = by_pop.loc[pop, "p"], by_pop.loc[pop, "q"]
        weight = "bold" if q < ALPHA else "normal"
        ax.set_title(f"{pop}\np = {p:.3g}, q = {q:.3g}", fontsize=11, fontweight=weight)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Relative frequency (%)")
    fig.suptitle("Melanoma, miraclib, PBMC: responders vs non-responders", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
