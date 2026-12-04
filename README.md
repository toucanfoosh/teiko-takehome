# Miraclib immune profiling

A Python pipeline and Streamlit dashboard for the Loblaw Bio cell count data in `cell-count.csv`. It loads the data into SQLite, computes per-sample population frequencies, compares responders with non-responders, and answers the baseline subset questions.

## Run it

In GitHub Codespaces or any machine with Python 3.10 or newer (the Codespace uses 3.11):

```bash
make setup       # install dependencies
make pipeline    # build cell_counts.db and write outputs/
make dashboard   # serve the dashboard on port 8501
```

`make test` runs the test suite. `tests/test_pipeline.py` checks the real data. The `tests/test_mock_*.py` files build small fake CSVs to cover edge cases in the loader, the analysis and the full pipeline.

To run your own SQL, edit the `SQL` string in `query.py` and run `python query.py`. Its header lists every table and column.

The repo includes a `.devcontainer` that runs `make setup` when the Codespace is created and forwards port 8501.

## Dashboard

- Live: <https://miraclib-immune-profiling.streamlit.app>
- Local: <http://localhost:8501>
- Codespaces: after `make dashboard`, open the **Ports** tab and click the forwarded address for port 8501 (it looks like `https://<codespace-name>-8501.app.github.dev`).

The dashboard reads `cell_counts.db` and builds it from `cell-count.csv` on first load if it's missing, so it also works on a fresh clone or a hosted Streamlit deploy. It has three tabs:

- **Frequencies**: the Part 2 table for all 52,500 sample and population rows, with population and sample filters and a CSV download.
- **Responders**: Part 3 boxplots for all five populations and the statistics table. The time selector reruns the tests for day 0, 7 or 14 alone.
- **Baseline subset**: Part 4 counts by project, response and sex, and the average B cell answer.

## What the pipeline does

`make pipeline` runs two scripts in order.

1. `load_data.py` creates `cell_counts.db` in the repo root from `schema.sql` and loads every row of `cell-count.csv` in one transaction. It builds into a temp file and then replaces any old database, so a running dashboard never reads a half-built one. If the build or the final swap fails, the old database stays and no temp file is left behind.

   The loader accepts files saved with an Excel byte-order mark and normalizes casing, so `Yes`, `Melanoma` and `pbmc` load as `yes`, `melanoma` and `PBMC`. It stops with an error that names the CSV line, sample and column when a count is blank, negative or not a whole number, when an age or timepoint isn't a whole number, when a required field is blank, when a sample ID repeats, or when response or sex is outside `yes`/`no` or `M`/`F`. For example: `CSV line 3, sample s42, column nk_cell: count -5 is negative`. It also stops if one subject has conflicting metadata across rows.
2. `run_pipeline.py` runs Parts 2 to 4 against the database and writes these files to `outputs/`:

| File | Contents |
| --- | --- |
| `frequency_table.csv` | Part 2: `sample, total_count, population, count, percentage` |
| `responder_stats.csv` | Part 3: medians, U, p, q, effect size and per-subject p for each population |
| `responder_boxplots.png` | Part 3: responders vs non-responders, one panel per population |
| `baseline_by_project.csv` | Part 4: baseline samples per project |
| `baseline_by_response.csv` | Part 4: baseline subjects by response |
| `baseline_by_sex.csv` | Part 4: baseline subjects by sex |
| `summary.md` | All answers in one place |

## Database schema

```
projects    (project_id PK)
subjects    (subject_id PK, project_id FK, condition, age, sex, treatment, response)
samples     (sample_id PK, subject_id FK, sample_type, time_from_treatment_start)
populations (name PK, display_order)
cell_counts (sample_id FK, population FK, count, PK(sample_id, population))
```

Subject metadata such as condition, sex, treatment and response is stored once per subject, so it can't drift between that subject's samples. A blank response (healthy subjects) is stored as NULL.

Counts are stored in long form, with one row per sample and population. Adding a new cell population means adding a row to `populations`, with no schema change, and every frequency query works per population without listing columns.

This layout scales to hundreds of projects and thousands of samples. New projects and subjects are plain inserts. The indexes on `subjects (condition, treatment, response, sex)` and `samples (subject_id, sample_type, time_from_treatment_start)` match the filters the analysis uses. Analytics like per-sample totals run as SQL window functions, so they stay in the database. A larger deployment could move the same schema to Postgres unchanged.

## Analysis

**Part 2.** For each sample, `total_count` is the sum of the five populations and `percentage` is `100 * count / total_count`. This is computed in one SQL query (`analysis/frequencies.py`). A sample whose counts are all zero keeps its rows with an empty percentage.

**Part 3.** The comparison uses melanoma patients on miraclib, PBMC samples only, with a response of yes or no (`analysis/stats.py`). For each population it runs a two-sided Mann-Whitney U test on relative frequency, since frequencies aren't normally distributed. P-values are corrected across the five populations with Benjamini-Hochberg, and a population counts as significant at q < 0.05. The effect size is the rank-biserial correlation r, which is positive when responders run higher. Samples with an empty percentage are left out of the tests and boxplots.

Each subject contributes up to three samples (days 0, 7 and 14). As a check that repeated samples don't inflate the result, `p_subject` repeats the test on each subject's mean frequency.

**Part 4.** All queries run in SQL (`analysis/subsets.py`). The baseline subset is melanoma, miraclib, PBMC, time 0. Project counts are samples, and response and sex counts are distinct subjects. If no sample matches the average B cell question, the answer shows as `n/a`.

## Results

**Part 3.** No population differs significantly between responders and non-responders after FDR correction.

| Population | Median responders % | Median non-responders % | p | q | r |
| --- | --- | --- | --- | --- | --- |
| b_cell | 9.43 | 9.79 | 0.0557 | 0.139 | -0.050 |
| cd8_t_cell | 24.73 | 24.60 | 0.639 | 0.639 | -0.012 |
| cd4_t_cell | 30.22 | 29.66 | 0.0133 | 0.0667 | +0.064 |
| nk_cell | 14.51 | 14.80 | 0.121 | 0.202 | -0.040 |
| monocyte | 19.61 | 19.94 | 0.163 | 0.204 | -0.036 |

CD4 T cells come closest. Responders run slightly higher (p = 0.013, per-subject p = 0.012), but the result doesn't hold after correcting for five tests (q = 0.067), and the effect is small (r = 0.064). That makes CD4 T cells a lead worth testing in a new cohort, but the data doesn't support it as a response predictor yet.

**Part 4.** There are 656 melanoma PBMC baseline samples from miraclib-treated patients.

- Samples by project: prj1 384, prj3 272
- Subjects by response: 331 responders, 325 non-responders
- Subjects by sex: 344 male, 312 female

The average B cell count for melanoma males who responded, at time 0, across all sample types and treatments, is **10206.15**. It averages 485 samples (363 PBMC and 122 WB; 238 miraclib and 247 phauximab), one per subject.

## Project layout

```
cell-count.csv        source data
schema.sql            database schema
load_data.py          Part 1: builds cell_counts.db
run_pipeline.py       Parts 2-4: writes outputs/
analysis/             db helpers, frequencies, stats, subsets
dashboard/app.py      Streamlit dashboard
tests/                pytest suite
outputs/              pipeline results
Makefile              setup, pipeline, dashboard, test
```
