"""Run Parts 2-4 against cell_counts.db and write results to outputs/.

Usage: python run_pipeline.py  (after python load_data.py)
"""

from __future__ import annotations

import sys

from analysis import frequencies, stats, subsets
from analysis.db import OUTPUT_DIR, connect


def _md_table(df) -> str:
    header = "| " + " | ".join(df.columns) + " |"
    rule = "| " + " | ".join("---" for _ in df.columns) + " |"
    body = ["| " + " | ".join(str(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join([header, rule, *body])


def main() -> int:
    OUTPUT_DIR.mkdir(exist_ok=True)
    conn = connect()
    try:
        # Part 2
        freq = frequencies.frequency_table(conn)
        freq.to_csv(OUTPUT_DIR / "frequency_table.csv", index=False)

        # Part 3
        resp = stats.responder_frame(conn)
        result = stats.compare(resp)
        result.to_csv(OUTPUT_DIR / "responder_stats.csv", index=False)
        stats.boxplot_png(resp, result, OUTPUT_DIR / "responder_boxplots.png")

        # Part 4
        project = subsets.by_project(conn)
        response = subsets.by_response(conn)
        sex = subsets.by_sex(conn)
        project.to_csv(OUTPUT_DIR / "baseline_by_project.csv", index=False)
        response.to_csv(OUTPUT_DIR / "baseline_by_response.csv", index=False)
        sex.to_csv(OUTPUT_DIR / "baseline_by_sex.csv", index=False)
        n_baseline = len(subsets.baseline_samples(conn))
        bcell_mean = subsets.male_melanoma_responder_bcell_mean(conn)
    finally:
        conn.close()

    significant = result.loc[result["significant"], "population"].tolist()
    sig_line = ", ".join(significant) if significant else "none"
    nominal = result.loc[result["p"] < stats.ALPHA, "population"].tolist()
    nominal_line = ", ".join(nominal) if nominal else "none"

    shown = result[["population", "median_responders", "median_non_responders", "U", "p", "q", "r", "p_subject"]].copy()
    for col in ["median_responders", "median_non_responders"]:
        shown[col] = shown[col].map(lambda v: f"{v:.2f}")
    for col in ["p", "q", "p_subject"]:
        shown[col] = shown[col].map(lambda v: f"{v:.3g}")
    shown["U"] = shown["U"].map(lambda v: f"{v:.0f}")
    shown["r"] = shown["r"].map(lambda v: f"{v:.3f}")

    summary = f"""# Pipeline summary

## Part 2: frequency table

{len(freq):,} rows ({freq['sample'].nunique():,} samples x {freq['population'].nunique()} populations). See `frequency_table.csv`.

## Part 3: responders vs non-responders

Melanoma, miraclib, PBMC samples. Two-sided Mann-Whitney U per population, Benjamini-Hochberg FDR across the five, significant at q < {stats.ALPHA}.
`p_subject` repeats the test on per-subject mean frequencies.

{_md_table(shown)}

Significant after FDR: **{sig_line}**

Uncorrected p < {stats.ALPHA}: {nominal_line}

![Boxplots](responder_boxplots.png)

## Part 4: baseline subset

Melanoma, miraclib, PBMC samples at time 0: {n_baseline:,} samples.

Samples by project:

{_md_table(project)}

Subjects by response:

{_md_table(response)}

Subjects by sex:

{_md_table(sex)}

Average B cell count for melanoma male responders at time 0 (all sample types and treatments): **{bcell_mean}**
"""
    (OUTPUT_DIR / "summary.md").write_text(summary)

    print(f"Frequency table: {len(freq):,} rows")
    print(f"Significant after FDR (q < {stats.ALPHA}): {sig_line}")
    print(f"Uncorrected p < {stats.ALPHA}: {nominal_line}")
    print(f"Baseline samples: {n_baseline:,}")
    print("By project: " + ", ".join(f"{r.project}={r.samples}" for r in project.itertuples()))
    print("By response: " + ", ".join(f"{r.response}={r.subjects}" for r in response.itertuples()))
    print("By sex: " + ", ".join(f"{r.sex}={r.subjects}" for r in sex.itertuples()))
    print(f"Male melanoma responder mean B cells at time 0: {bcell_mean}")
    print(f"Wrote results to {OUTPUT_DIR.name}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
