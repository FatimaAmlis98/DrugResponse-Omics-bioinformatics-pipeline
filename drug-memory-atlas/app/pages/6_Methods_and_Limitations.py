import streamlit as st

from data import ROOT

st.set_page_config(page_title="Methods and limitations", layout="wide")
st.title("Methods, decisions and limitations")
for name, rel in [
    ("Methodology", "docs/methodology.md"),
    ("Analysis decisions", "docs/analysis_decisions.md"),
    ("Project status", "PROJECT_STATUS.md"),
]:
    p = ROOT / rel
    with st.expander(name, expanded=name == "Methodology"):
        st.markdown(p.read_text() if p.exists() else f"`{rel}` not found.")
