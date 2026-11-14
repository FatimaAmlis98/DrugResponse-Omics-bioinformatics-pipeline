"""Build data/processed from data/raw.

Outputs
  data/processed/gene_sets.csv          one row per gene (sets + screening/network flags)
  data/processed/gi_metrics.csv         GI degree (both thresholds, both signs) + similarity
  data/processed/covariates.csv         essentiality, expression proxies, pleiotropy, SMF
  data/processed/id_mapping_report.csv  every Berry & Gasch identifier and how it mapped
  data/processed/build_log.json         counts, mapping summary, checks
  data/interim/gi_pairs.parquet         strain-pair GI table mapped to ORFs (large; git-ignored)
  data/interim/similarity_gene.parquet  gene x gene profile similarity (large; git-ignored)

Run:  uv run python scripts/build_dataset.py
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from stressnet import config as C
from stressnet import gi, loaders
from stressnet.ids import IdMapper
from stressnet.ingest import parse_acquired, parse_basal, parse_sgd_features

warnings.filterwarnings("ignore", category=FutureWarning)
ROOT = Path(__file__).resolve().parents[1]
RAW, PROC, INTERIM = ROOT / "data" / "raw", ROOT / "data" / "processed", ROOT / "data" / "interim"
PROC.mkdir(parents=True, exist_ok=True)
INTERIM.mkdir(parents=True, exist_ok=True)
log: dict = {}


def say(msg: str) -> None:
    print(msg, flush=True)


# ------------------------------------------------------------------ 1. identifiers
feat = parse_sgd_features(RAW / "sgd" / "SGD_features.tab")
mapper = IdMapper(feat)
bg_dir = RAW / "berry_gasch_2011"
basal = parse_basal(bg_dir)
acq = parse_acquired(bg_dir)
hits = pd.concat([basal, acq], ignore_index=True)
m = mapper.map_many(hits["source_id"])
hits = pd.concat([hits.reset_index(drop=True), m.drop(columns="source_id")], axis=1)
hits.to_csv(PROC / "id_mapping_report.csv", index=False)
log["berry_gasch_mapping"] = hits.groupby("mapping_status")["source_id"].nunique().to_dict()
unmapped = hits[~hits["mapping_status"].isin(["exact", "alias", "standard_name"])]
log["berry_gasch_unmapped"] = unmapped[["source_id", "condition", "mapping_status", "mapping_note"]] \
    .to_dict(orient="records")
log["berry_gasch_renamed"] = hits.loc[hits["mapping_status"] != "exact", ["source_id", "orf", "mapping_status"]] \
    .drop_duplicates().to_dict(orient="records")
say(f"Berry & Gasch identifiers: {log['berry_gasch_mapping']}; unmapped rows: {len(unmapped)}")
mapped = hits[hits["orf"].notna()]

basal_set = set(mapped.loc[mapped["set"] == "basal", "orf"])
cond_sets = {c: set(mapped.loc[(mapped["set"] == "acquired") & (mapped["condition"] == c), "orf"])
             for c in sorted(mapped.loc[mapped["set"] == "acquired", "condition"].unique())}
acquired_set = set().union(*(cond_sets[c] for c in C.ACQUIRED_CONDITIONS))

screened = loaders.berry_gasch_screened(bg_dir / "pgen.1002353.s009_TableS5.xls")
sm = mapper.map_many(screened["source_id"])
screened = pd.concat([screened.reset_index(drop=True), sm.drop(columns="source_id")], axis=1)
log["berry_gasch_screened_mapping"] = screened.groupby("mapping_status")["source_id"].nunique().to_dict()
screened_set = set(screened["orf"].dropna())
log["berry_gasch_screened_unmapped"] = sorted(screened.loc[screened["orf"].isna(), "source_id"].unique())
not_screened_hits = sorted((basal_set | acquired_set) - screened_set)
log["hits_not_in_TableS5"] = not_screened_hits

# ------------------------------------------------------------------ 2. GI pairs
strains = loaders.costanzo_strain_table(RAW / "costanzo2016" / "extracted" / "strain_ids_and_single_mutant_fitness.xlsx")
pairs_path = INTERIM / "gi_pairs.parquet"
say("reading Costanzo pairwise GI files (NxN, ExN, ExE) ...")
pairs, smap = loaders.load_costanzo_pairs(RAW / "costanzo2016" / "extracted", mapper, strains, C.GI_SCREENS)
pairs[["gene_a", "gene_b", "eps", "p", "screen", "arraytype", "query_strain", "array_strain"]].to_parquet(pairs_path)
smap.to_csv(PROC / "costanzo_strain_mapping.csv", index=False)
log["gi_pairs_rows"] = len(pairs)
log["gi_pairs_by_screen"] = pairs["screen"].value_counts().to_dict()
log["costanzo_strain_mapping"] = smap["mapping_status"].value_counts().to_dict()
log["costanzo_strains_unmapped"] = smap.loc[smap["orf"].isna(), "strain_id"].tolist()
gi_genes = set(pairs["gene_a"].cat.categories) | set(pairs["gene_b"].cat.categories)
say(f"GI pairs: {len(pairs):,}; genes: {len(gi_genes):,}")

metrics = []
edges_neg = {}
for tname, t in C.THRESHOLDS.items():
    for sign in gi.SIGNS:
        d = gi.gi_degree(pairs, sign, t.eps_for(sign), t.p, C.GI_COLLAPSE)
        short = "neg" if sign == "negative" else "pos"
        metrics.append(d[["degree", "degree_frac"]].add_prefix(f"{short}_").add_suffix(f"_{tname}"))
        if tname == next(iter(C.THRESHOLDS)) and sign == "negative":
            metrics.append(d[["n_tested"]].rename(columns={"n_tested": "n_partners_tested"}))
    edges_neg[tname] = gi.significant_edges(pairs, C.PLEIOTROPY_SIGN, t.eps_for(C.PLEIOTROPY_SIGN), t.p,
                                            C.GI_COLLAPSE)
gim = pd.concat(metrics, axis=1)
say("GI degrees computed")

# ------------------------------------------------------------------ 3. similarity
vals, rorfs, corfs, simrep = loaders.load_similarity_matrix(
    RAW / "costanzo2016" / "extracted" / "Global_Similarity_Network.txt", mapper)
log["similarity_strain_ids_unmapped"] = simrep.loc[simrep["orf"].isna(), "source_id"].tolist()
sim = gi.collapse_similarity(vals, rorfs, corfs)
del vals
sim.to_parquet(INTERIM / "similarity_gene.parquet")
log["similarity_genes"] = int(sim.shape[0])
say(f"similarity matrix collapsed to {sim.shape[0]} genes")

basal_only = basal_set - acquired_set
acquired_only = acquired_set - basal_set
both = basal_set & acquired_set
simcols = pd.DataFrame(index=sim.index)
simcols[f"sim_degree_pcc{C.SIMILARITY_EDGE_PCC}"] = gi.similarity_degree(sim, C.SIMILARITY_EDGE_PCC)
for name, s in (("basal_only", basal_only), ("acquired_only", acquired_only), ("both", both)):
    simcols[f"mean_sim_to_{name}"] = gi.mean_similarity_to_set(sim, s)
gim = gim.join(simcols, how="outer")
gim["in_gi_pairs"] = gim.index.isin(gi_genes)
gim["in_similarity"] = gim.index.isin(sim.index)
gim.index.name = "orf"

# ------------------------------------------------------------------ 4. gene sets
universe = sorted(basal_set | acquired_set | screened_set | gi_genes | set(sim.index))
gs = pd.DataFrame(index=pd.Index(universe, name="orf"))
gs["standard_name"] = [mapper.standard_name(o) for o in gs.index]
gs["basal"] = gs.index.isin(basal_set)
for c, s in cond_sets.items():
    gs[f"acq_{c}"] = gs.index.isin(s)
gs["acquired"] = gs.index.isin(acquired_set)
gs["category"] = np.select([gs["basal"] & gs["acquired"], gs["basal"], gs["acquired"]],
                           ["both", "basal_only", "acquired_only"], default="none")
gs["screened_berry_gasch"] = gs.index.isin(screened_set)
gs["in_gi_network"] = gs.index.isin(gi_genes)
gs["in_similarity"] = gs.index.isin(sim.index)
gs["analysis_background"] = gs["screened_berry_gasch"] & gs["in_gi_network"]
src = mapped.groupby("orf").apply(
    lambda d: ";".join(f"{r.source_file}:{r.source_col}{r.source_row}({r.source_id})" for r in d.itertuples()),
    include_groups=False)
gs["source_cells"] = src.reindex(gs.index)
gs = gs.rename(columns={"acq_Tunicamycin": "acq_Tunicamycin_not_used"})
gs.to_csv(PROC / "gene_sets.csv")
log["category_counts"] = gs["category"].value_counts().to_dict()
log["category_counts_in_background"] = gs.loc[gs["analysis_background"], "category"].value_counts().to_dict()
log["analysis_background_size"] = int(gs["analysis_background"].sum())
say(f"categories: {log['category_counts']}; in background: {log['category_counts_in_background']}")

gim = gim.reindex(gs.index)
gim.to_csv(PROC / "gi_metrics.csv", float_format="%.6g")

# ------------------------------------------------------------------ 5. covariates
cov = pd.DataFrame(index=gs.index)
ess = loaders.sgd_essential(RAW / "sgd" / "phenotype_data.tab").set_index("orf")
cov["essential"] = ess["essential"].astype(bool).reindex(cov.index, fill_value=False)
cov["essential_any_evidence"] = ess["essential_any"].astype(bool).reindex(cov.index, fill_value=False)
pax = loaders.paxdb_abundance(RAW / "paxdb" / "4932-WHOLE_ORGANISM-integrated.txt").set_index("orf")
cov["protein_abundance_ppm"] = pax["abundance_ppm"].reindex(cov.index)
cov["log10_protein_abundance"] = np.log10(cov["protein_abundance_ppm"].where(cov["protein_abundance_ppm"] > 0))
pp = loaders.sgd_protein_properties(RAW / "sgd" / "protein_properties.tab").drop_duplicates("orf").set_index("orf")
cov["cai"] = pp["cai"].reindex(cov.index)
st = strains.copy()
st["orf"] = mapper.map_many(st["orf_source"])["orf"].to_numpy()
st = st[~st["strain_id"].str.contains("_damp", case=False)]
cov["single_mutant_fitness_30C"] = st.groupby("orf")["smf_30"].median().reindex(cov.index)
slim = loaders.sgd_go_slim(RAW / "sgd" / "go_slim_mapping.tab", aspect="P")
for tname, e in edges_neg.items():
    pl = gi.partner_process_diversity(e, slim)
    cov[f"pleiotropy_n_terms_{tname}"] = pl["pleiotropy_n_terms"].reindex(cov.index)
    cov[f"pleiotropy_eff_terms_{tname}"] = pl["pleiotropy_eff_terms"].reindex(cov.index)
    cov[f"n_neg_partners_{tname}"] = pl["n_partners"].reindex(cov.index)
# genes in the GI network with no significant partner have pleiotropy 0, not missing
in_net = gs["in_gi_network"]
for c in [c for c in cov.columns if c.startswith(("pleiotropy_n_terms", "n_neg_partners"))]:
    cov.loc[in_net & cov[c].isna(), c] = 0
cov.to_csv(PROC / "covariates.csv", float_format="%.6g")
log["covariate_non_missing"] = cov.notna().sum().astype(int).to_dict()

# sanity check: our pleiotropy vs Costanzo Data File S7 (hub genes only)
s7 = pd.concat(pd.read_excel(RAW / "costanzo2016" / "Data_File_S7_Pleiotropic_gene_analysis.xlsx",
                             sheet_name=None).values(), ignore_index=True)
s7["orf"] = mapper.map_many(s7["Systematic name"])["orf"].to_numpy()
s7["costanzo_pleiotropy"] = s7[["Essential (TSA)-derived pleiotropy", "Nonessential (DMA)-derived pleiotropy"]] \
    .apply(pd.to_numeric, errors="coerce").max(axis=1)
s7 = s7.groupby("orf")["costanzo_pleiotropy"].max()
chk = pd.concat([s7, cov["pleiotropy_eff_terms_intermediate"], cov["pleiotropy_n_terms_intermediate"]], axis=1).dropna()
log["pleiotropy_vs_costanzo_S7"] = {
    "n_genes": len(chk),
    "spearman_eff_terms": float(spearmanr(chk.iloc[:, 0], chk.iloc[:, 1]).statistic),
    "spearman_n_terms": float(spearmanr(chk.iloc[:, 0], chk.iloc[:, 2]).statistic),
}

# threshold check: Costanzo S7 "Nonessential (DMA)-derived interaction degree" should equal the
# number of distinct DMA array genes with a significant negative GI for that query strain
s7raw = pd.concat(pd.read_excel(RAW / "costanzo2016" / "Data_File_S7_Pleiotropic_gene_analysis.xlsx",
                                sheet_name=None).values(), ignore_index=True).drop_duplicates("Strain ID")
ti = C.THRESHOLDS["intermediate"]
sig = pairs[(pairs["eps"] < -ti.neg_eps) & (pairs["p"] < ti.p) & pairs["arraytype"].astype(str).str.startswith("DMA")]
qdeg = sig.groupby("query_strain", observed=True)["gene_b"].nunique()
s7raw["qstrain"] = s7raw["Systematic name"].astype(str) + "_" + s7raw["Strain ID"].astype(str)
cmp_ = pd.DataFrame({"published": pd.to_numeric(s7raw["Nonessential (DMA)-derived interaction degree"], errors="coerce").to_numpy(),
                     "ours": qdeg.reindex(s7raw["qstrain"]).to_numpy()}).dropna()
diff = (cmp_["ours"] - cmp_["published"]).abs()
log["degree_check_vs_costanzo_S7_DMA"] = {
    "n_query_strains": len(cmp_), "exact": int((diff == 0).sum()), "within_2": int((diff <= 2).sum()),
    "within_5pct": int((diff <= 0.05 * cmp_["published"]).sum()),
    "spearman": float(spearmanr(cmp_["ours"], cmp_["published"]).statistic)}
say(f"degree check vs Costanzo S7: {log['degree_check_vs_costanzo_S7_DMA']}")

# ------------------------------------------------------------------ 6. traceability check
for col in ("basal", "acquired"):
    genes = set(gs.index[gs[col]])
    assert genes <= set(mapped["orf"]), f"{col} genes not traceable to data/raw"
assert gs.loc[gs["category"] != "none", "source_cells"].notna().all()
log["traceability"] = "every gene with category != none has source_cells pointing into data/raw"
(PROC / "build_log.json").write_text(json.dumps(log, indent=2, default=str))
say(json.dumps({k: v for k, v in log.items() if not isinstance(v, list)}, indent=2, default=str))
