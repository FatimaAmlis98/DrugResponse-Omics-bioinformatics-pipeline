import streamlit as st

from data import download, read_csv, read_json, require

st.set_page_config(page_title="Pathways", layout="wide")
st.title("Pathway-level persistence (MSigDB Hallmark)")

params = read_json("statistical_results/pathways/run_parameters.json")
if params is None:
    st.warning("Pathway results not found. Run scripts/run_pathways.py.")
    st.stop()
if not params.get("parameters", {}).get("expression_residualized"):
    st.error(
        "These pathway results predate the expression-bias correction (decision D15) and are superseded. "
        "They are hidden until scripts/run_pathways.py is re-run."
    )
    st.stop()

rel = "statistical_results/pathways/pathway_evidence_levels.csv"
ev = require(read_csv(rel), rel)
levels = st.multiselect(
    "Evidence level",
    sorted(ev.evidence_level.astype(str).unique()),
    default=[x for x in ["E4", "E5"] if x in set(ev.evidence_level)],
)
st.dataframe(ev[ev.evidence_level.isin(levels)] if levels else ev, use_container_width=True, hide_index=True)
download(ev, "pathway_evidence_levels.csv")

calls = read_csv("statistical_results/pathways/pathway_calls_matrix.csv")
if calls is not None:
    st.subheader("Calls per study")
    st.dataframe(calls, use_container_width=True, hide_index=True)
st.caption(
    "Rankings are residualised by expression before preranked GSEA, so a pathway is called only if it changes "
    "more than genes of similar expression (decision D15). E4 requires the same direction in independent studies "
    "(decision D12). Enrichment is not mechanism."
)
