"""Streamlit dashboard for the Part 2-4 results.

Run with `make dashboard`. Builds cell_counts.db first if it is missing.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from analysis import frequencies, stats, subsets  # noqa: E402
from analysis.db import DB_PATH, POPULATIONS, connect  # noqa: E402
from load_data import build_database  # noqa: E402

INK = "#1E2A32"
RESPONDER = "#1B7F79"
NON_RESPONDER = "#8C939B"
SLATE = "#4F5F69"
RESPONSE_LABELS = {"yes": "Responders", "no": "Non-responders"}
TIMEPOINTS = {"All": None, "Day 0": 0, "Day 7": 7, "Day 14": 14}

st.set_page_config(page_title="Miraclib immune profiling", layout="wide")


# Cached loaders are keyed on the DB file's mtime so a fresh `make pipeline` is picked up.
@st.cache_data(show_spinner="Loading samples...")
def load_frequencies(mtime: float) -> pd.DataFrame:
    conn = connect()
    try:
        return frequencies.frequency_table(conn)
    finally:
        conn.close()


@st.cache_data(show_spinner="Running tests...")
def load_responders(mtime: float, timepoint: int | None) -> tuple[pd.DataFrame, pd.DataFrame]:
    conn = connect()
    try:
        df = stats.responder_frame(conn, timepoint)
    finally:
        conn.close()
    return df, stats.compare(df)


@st.cache_data
def load_baseline(mtime: float) -> dict:
    conn = connect()
    try:
        return {
            "samples": len(subsets.baseline_samples(conn)),
            "project": subsets.by_project(conn),
            "response": subsets.by_response(conn),
            "sex": subsets.by_sex(conn),
            "bcell": subsets.male_melanoma_responder_bcell_mean(conn),
        }
    finally:
        conn.close()


def style_figure(fig, height: int):
    fig.update_layout(
        height=height,
        margin={"l": 8, "r": 8, "t": 8, "b": 8},
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font={"color": INK},
        legend_title_text="",
    )
    fig.update_yaxes(gridcolor="#E3E7EA", zeroline=False)
    fig.update_xaxes(showgrid=False)
    return fig


def count_bars(df: pd.DataFrame, label: str, value: str, colors: list[str] | str):
    fig = px.bar(df, x=label, y=value, text=value)
    fig.update_traces(marker_color=colors, textposition="outside", cliponaxis=False, textfont_size=14)
    fig.update_layout(bargap=0.45)
    fig.update_xaxes(title_text="")
    fig.update_yaxes(title_text="", showticklabels=False, showgrid=False)
    return style_figure(fig, 240)


st.title("Miraclib immune profiling")

if not DB_PATH.exists():
    # cell_counts.db is gitignored, so a fresh clone or hosted deploy builds it on first load.
    with st.spinner("Building database..."):
        build_database()

mtime = DB_PATH.stat().st_mtime
freq = load_frequencies(mtime)
st.caption(f"{freq['sample'].nunique():,} samples loaded from `{DB_PATH.name}`")

tab_freq, tab_resp, tab_base = st.tabs(["Frequencies", "Responders", "Baseline subset"])

with tab_freq:
    left, right = st.columns([3, 2])
    pops = left.multiselect("Populations", POPULATIONS, default=POPULATIONS)
    query = right.text_input("Sample", placeholder="sample00042")
    view = freq[freq["population"].isin(pops)]
    if query:
        view = view[view["sample"].str.contains(query.strip(), case=False, regex=False)]
    st.dataframe(
        view,
        hide_index=True,
        width="stretch",
        height=460,
        column_config={
            "sample": "Sample",
            "total_count": st.column_config.NumberColumn("Total count", format="%d"),
            "population": "Population",
            "count": st.column_config.NumberColumn("Count", format="%d"),
            "percentage": st.column_config.NumberColumn("Percentage", format="%.2f%%"),
        },
    )
    meta, download = st.columns([3, 1])
    meta.caption(f"{len(view):,} rows")
    download.download_button(
        "Download CSV",
        view.to_csv(index=False).encode(),
        file_name="frequency_table.csv",
        mime="text/csv",
        width="stretch",
    )

with tab_resp:
    st.markdown("**Melanoma · miraclib · PBMC samples**")
    choice =st.segmented_control("Time from treatment start", list(TIMEPOINTS), default="All")
    timepoint = TIMEPOINTS[choice or "All"]
    resp, result = load_responders(mtime, timepoint)

    plot_df = resp.assign(group=resp["response"].map(RESPONSE_LABELS))
    fig = px.box(
        plot_df,
        x="population",
        y="percentage",
        color="group",
        category_orders={"population": POPULATIONS, "group": list(RESPONSE_LABELS.values())},
        color_discrete_map={"Responders": RESPONDER, "Non-responders": NON_RESPONDER},
        labels={"population": "", "percentage": "Relative frequency (%)"},
    )
    fig.update_traces(marker={"size": 3, "opacity": 0.5})
    fig.update_layout(legend={"orientation": "h", "yanchor": "bottom", "y": 1.02, "x": 0})
    st.plotly_chart(style_figure(fig, 440))

    significant = result.loc[result["significant"], "population"].tolist()
    nominal = result.loc[result["p"] < stats.ALPHA, "population"].tolist()
    if significant:
        st.markdown(f"**Significant after FDR:** {', '.join(significant)}")
    else:
        line = "**No population significant after FDR**"
        if nominal:
            line += f" · uncorrected p < {stats.ALPHA}: {', '.join(nominal)}"
        st.markdown(line)

    table = result[
        ["population", "n_responders", "n_non_responders", "median_responders",
         "median_non_responders", "median_diff", "U", "p", "q", "r", "p_subject", "significant"]
    ]
    styled = table.style.apply(
        lambda row: ["font-weight: 700; color: " + RESPONDER if row["significant"] else "" for _ in row],
        axis=1,
    )
    st.dataframe(
        styled,
        hide_index=True,
        width="stretch",
        column_config={
            "population": "Population",
            "n_responders": st.column_config.NumberColumn("n resp.", help="Responder samples"),
            "n_non_responders": st.column_config.NumberColumn("n non-resp.", help="Non-responder samples"),
            "median_responders": st.column_config.NumberColumn("Median resp. %", format="%.2f"),
            "median_non_responders": st.column_config.NumberColumn("Median non-resp. %", format="%.2f"),
            "median_diff": st.column_config.NumberColumn("Δ median", format="%+.2f"),
            "U": st.column_config.NumberColumn("U", format="%.0f", help="Mann-Whitney U, two-sided"),
            "p": st.column_config.NumberColumn("p", format="%.4f"),
            "q": st.column_config.NumberColumn("q", format="%.4f", help="Benjamini-Hochberg FDR across the five populations"),
            "r": st.column_config.NumberColumn("r", format="%+.3f", help="Rank-biserial effect size; positive means responders higher"),
            "p_subject": st.column_config.NumberColumn("p (per subject)", format="%.4f", help="Same test on each subject's mean frequency"),
            "significant": st.column_config.CheckboxColumn("q < 0.05"),
        },
    )

with tab_base:
    base = load_baseline(mtime)
    top_left, top_right = st.columns(2)
    top_left.metric("Melanoma · miraclib · PBMC · day 0 samples", f"{base['samples']:,}")
    top_right.metric(
        "Mean B cells, male melanoma responders at day 0",
        base["bcell"],
        help="All sample types and treatments",
    )

    col_project, col_response, col_sex = st.columns(3)
    with col_project:
        st.markdown("**Samples by project**")
        st.plotly_chart(
            count_bars(base["project"], "project", "samples", SLATE),
        )
    with col_response:
        st.markdown("**Subjects by response**")
        st.plotly_chart(
            count_bars(base["response"], "response", "subjects", [RESPONDER, NON_RESPONDER]),
        )
    with col_sex:
        st.markdown("**Subjects by sex**")
        st.plotly_chart(
            count_bars(base["sex"], "sex", "subjects", SLATE),
        )
