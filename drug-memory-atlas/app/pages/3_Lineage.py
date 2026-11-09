import plotly.express as px
import streamlit as st

from data import COLORS, download, nice_drug, read_csv

st.set_page_config(page_title="Lineage", layout="wide")
st.title("Clonal selection vs within-lineage change")
st.markdown(
    "The post-treatment shift in each gene's mean expression is split into **selection** (clone frequencies "
    "changed; clone states as before treatment), **within-lineage** (the same clones changed state) and a "
    "**remainder** (clones seen in only one condition). Shares are of the gene-wide shift vector."
)

sources = {
    "Melanoma GSE279162 (vs untreated)": "statistical_results/GSE279162/decomposition_summary.csv",
    "CRC organoid MSS Exp 1": "statistical_results/Oliveira2025/decomposition_summary.csv",
    "Melanoma GSE253739 (round 1 → round 2)": "statistical_results/GSE253739/decomposition_summary.csv",
}
choice = st.selectbox("Dataset", list(sources))
d = read_csv(sources[choice])
if d is None:
    st.warning(f"Not available yet: reports/{sources[choice]} has not been produced by the pipeline.")
    st.stop()
if "comparison" in d and "drug" in d:
    d["label"] = d.drug.map(nice_drug) + " · " + d.comparison
elif "comparison" in d:
    d["label"] = d.comparison
else:
    d["label"] = d["first"] + " → " + d["second"]
long = d.melt(
    id_vars="label",
    value_vars=["share_selection", "share_within_lineage", "share_remainder"],
    var_name="component",
    value_name="share",
)
long["component"] = long.component.str.replace("share_", "").str.replace("_", "-")
fig = px.bar(
    long,
    x="share",
    y="label",
    color="component",
    orientation="h",
    barmode="relative",
    color_discrete_sequence=COLORS,
    height=32 * len(d) + 160,
)
fig.update_layout(yaxis_title=None, legend=dict(orientation="h", y=-0.15), margin=dict(l=10, r=10, t=10, b=10))
st.plotly_chart(fig, use_container_width=True)
st.dataframe(d, use_container_width=True, hide_index=True)
download(d, "decomposition_summary.csv")

div_src = sources[choice].replace("decomposition_summary", "clone_diversity")
div = read_csv(div_src)
if div is not None:
    st.subheader("Clone diversity per sample")
    st.dataframe(div, use_container_width=True, hide_index=True)
st.caption(
    "Limits: n = 1 sample per condition; intervals reflect dependence on dominant clones, not biological "
    "replication; no time-matched untreated control; noise is attributed to the within-lineage term (see the "
    "negative control). In the organoid Experiment 2 cohorts clone complexity is too low for this decomposition."
)
