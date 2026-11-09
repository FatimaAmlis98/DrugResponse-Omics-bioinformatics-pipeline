import streamlit as st

from data import download, read_csv, require

st.set_page_config(page_title="Data Explorer", layout="wide")
st.title("Data Explorer")
st.caption("Datasets audited against GEO sample metadata, the papers' methods and repository file listings.")

rel = "data_audit/dataset_manifest.csv"
m = require(read_csv(rel), rel)
c1, c2, c3 = st.columns(3)
cancer = c1.multiselect("Cancer type", sorted(m.cancer_type.dropna().unique()))
tier = c2.multiselect("Inclusion tier", sorted(m.inclusion_tier.dropna().unique()))
lineage = c3.selectbox("Lineage barcodes", ["any", "yes", "no / unknown"])
f = m.copy()
if cancer:
    f = f[f.cancer_type.isin(cancer)]
if tier:
    f = f[f.inclusion_tier.isin(tier)]
if lineage == "yes":
    f = f[f.barcode_available.astype(str).str.startswith("yes")]
elif lineage == "no / unknown":
    f = f[~f.barcode_available.astype(str).str.startswith("yes")]
st.dataframe(
    f[
        [
            "accession",
            "study_title",
            "cancer_type",
            "model",
            "treatment",
            "withdrawal_duration",
            "rechallenge_status",
            "biological_replicates",
            "barcode_available",
            "inclusion_tier",
            "analysis_eligibility",
            "verification_status",
        ]
    ],
    use_container_width=True,
    hide_index=True,
)
download(f, "dataset_manifest_filtered.csv")

st.subheader("Harmonised sample metadata")
acc = st.selectbox(
    "GEO series",
    ["GSE145356", "GSE279162", "GSE253739", "GSE150949", "GSE299589", "GSE299711", "GSE142119", "GSE155341"],
)
t = read_csv(f"data_audit/geo_sample_tables/{acc}_samples.csv")
if t is None:
    st.info("No sample table for this accession.")
else:
    st.dataframe(t, use_container_width=True, hide_index=True)
    download(t, f"{acc}_samples.csv")
