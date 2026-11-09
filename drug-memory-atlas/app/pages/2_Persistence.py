import plotly.graph_objects as go
import streamlit as st

from data import COLORS, MUTED, download, persistence_table, read_csv

st.set_page_config(page_title="Persistence", layout="wide")
st.title("Persistence after a drug-free interval")
st.markdown(
    "**Projection** = share of the on-treatment expression signature still present after the drug-free "
    "interval (0 = fully reversed, 1 = fully persistent). The grey tick is a negative control "
    "(random split of the reference, or vehicle vs vehicle), which should be near 0."
)

df = persistence_table()
if df is None:
    st.warning("No persistence results found. Run the GSE145356 and organoid persistence scripts.")
    st.stop()
models = list(dict.fromkeys(df.model))
sel = st.multiselect("Model", models, default=models)
d = df[df.model.isin(sel)].reset_index(drop=True)
color = {m: COLORS[0] if "PDX" in m else COLORS[1] if "MSS" in m else COLORS[2] for m in models}
labels = d.model.str.split(",").str[0] + " · " + d.treatment
fig = go.Figure()
for m in sel:
    s = d[d.model == m]
    lab = labels[s.index]
    fig.add_trace(
        go.Scatter(
            x=s.projection,
            y=lab,
            mode="markers",
            name=m,
            marker=dict(size=10, color=color[m]),
            error_x=dict(
                type="data",
                symmetric=False,
                array=s.high - s.projection,
                arrayminus=s.projection - s.low,
                thickness=2,
                width=0,
            ),
            hovertemplate="%{y}<br>projection %{x:.2f}<extra>" + m + "</extra>",
        )
    )
fig.add_trace(
    go.Scatter(
        x=d.negative_control,
        y=labels,
        mode="markers",
        name="negative control",
        marker=dict(symbol="line-ns-open", size=12, color=MUTED),
        hovertemplate="negative control %{x:.2f}<extra></extra>",
    )
)
fig.update_layout(
    height=40 * len(d) + 160,
    xaxis_title="projection",
    yaxis=dict(autorange="reversed"),
    legend=dict(orientation="h", y=-0.12),
    margin=dict(l=10, r=10, t=10, b=10),
)
fig.add_vline(x=0, line_color="#c3c2b7")
st.plotly_chart(fig, use_container_width=True)
st.dataframe(d, use_container_width=True, hide_index=True)
download(d, "persistence_projection.csv")

st.subheader("CRC PDX: gene level (replicated, E3)")
g = read_csv("statistical_results/GSE145356/persistence_genes.csv")
if g is not None:
    g = g[g.persistence_ratio.notna()]
    n = int(g.withdrawal_significant_same_sign.sum())
    st.markdown(
        f"Of **{len(g):,}** treatment-responsive genes, **{n}** remain significantly altered "
        "(FDR < 0.05) in the same direction after regrowth."
    )
    st.dataframe(g[g.withdrawal_significant_same_sign].sort_values("beta_wd"), use_container_width=True)
st.caption(
    "Caveat: on-treatment and regrowth effects come from different sequencing batches, each vs its own "
    "vehicle (decision D4). Single-cell intervals are clone-cluster bootstraps, not biological replication."
)
