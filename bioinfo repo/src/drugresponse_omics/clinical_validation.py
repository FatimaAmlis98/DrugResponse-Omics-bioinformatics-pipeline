"""Phase 8: fixed-signature transport to neoadjuvant breast cancer cohorts (GEO).

Pre-registered in docs/final_research_protocol.md §3.9 and the 2026-11-03 amendment.
Nothing here is fitted on clinical data except the descriptive logistic models; signatures
are verified against their SHA256 lock before any GEO expression value is read.

Interpretation: both cohorts received combination regimens containing an anthracycline,
so results are REGIMEN-LEVEL associations with pathological complete response, not
drug-specific predictions and not clinical validation.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import logging
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import RidgeCV
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import KFold

from .audit import parse_geo_series_matrix
from .config import ProjectConfig
from .data_manifest import require_in_manifest
from .pathway_analysis import read_gmt, single_sample_scores
from .validation import signature_score

logger = logging.getLogger(__name__)
N_BOOT = 2000


class SignatureLockError(RuntimeError):
    pass


def verify_lock(tables) -> pd.DataFrame:
    """Return locked signatures only if they match the recorded SHA256 digest."""
    df = pd.read_csv(tables / "locked_signatures.csv")
    lock = json.loads((tables / "signature_lock.json").read_text())
    payload = df[["drug", "ensembl_gene_id", "direction"]].to_csv(index=False).encode()
    digest = hashlib.sha256(payload).hexdigest()
    if digest != lock["sha256_drug_gene_direction"]:
        raise SignatureLockError(f"Signature lock mismatch: {digest} != "
                                 f"{lock['sha256_drug_gene_direction']}")
    return df


def read_series_expression(path) -> pd.DataFrame:
    """Expression table of a GEO series matrix as probes × samples (float)."""
    with gzip.open(path, "rt", errors="replace") as fh:
        text = fh.read()
    start = text.index("!series_matrix_table_begin")
    start = text.index("\n", start) + 1
    end = text.index("!series_matrix_table_end")
    tab = pd.read_csv(io.StringIO(text[start:end]), sep="\t", index_col=0)
    tab.index = tab.index.astype(str).str.strip('"')
    tab.columns = [c.strip('"') for c in tab.columns]
    return tab.apply(pd.to_numeric, errors="coerce")


def probes_to_genes(expr: pd.DataFrame, probe_map: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Collapse to genes (single-gene probes; highest mean probe per gene); log2 if needed."""
    info: dict[str, Any] = {"probes_in_matrix": expr.shape[0]}
    raw_max = float(np.nanmax(expr.to_numpy()))
    if raw_max > 100:
        expr = np.log2(expr.clip(lower=1.0))
        info["log2_applied"] = True
    else:
        info["log2_applied"] = False
    info["raw_max"] = raw_max
    pm = probe_map[probe_map["usable"]].set_index("probe_id")["gene_symbol"]
    expr = expr.loc[expr.index.intersection(pm.index)].dropna(how="any")
    info["single_gene_probes_complete"] = expr.shape[0]
    means = expr.mean(axis=1)
    best = means.groupby(pm.loc[expr.index]).idxmax()
    genes = expr.loc[best.to_numpy()]
    genes.index = best.index
    info["genes"] = genes.shape[0]
    return genes.T, info  # samples × genes


def _boot_auc(y: np.ndarray, s: np.ndarray, rng) -> tuple[float, float]:
    vals = []
    n = len(y)
    for _ in range(N_BOOT):
        i = rng.integers(0, n, n)
        if y[i].min() == y[i].max():
            continue
        vals.append(roc_auc_score(y[i], s[i]))
    return tuple(np.percentile(vals, [2.5, 97.5]))


def _logit(y, X: pd.DataFrame) -> dict[str, float]:
    m = sm.Logit(y, sm.add_constant(X, has_constant="add")).fit(disp=0)
    ci = m.conf_int().loc[X.columns[0]]
    return {"or_per_sd": float(np.exp(m.params[X.columns[0]])),
            "or_ci_low": float(np.exp(ci[0])), "or_ci_high": float(np.exp(ci[1])),
            "p_value": float(m.pvalues[X.columns[0]])}


@dataclass
class Cohort:
    accession: str
    samples: pd.DataFrame
    expr: pd.DataFrame
    info: dict


def evaluate(score: pd.Series, y: pd.Series, er: pd.Series | None, rng) -> dict[str, Any]:
    """Pre-registered statistics for one (score, subset)."""
    j = pd.concat([score.rename("s"), y.rename("y")], axis=1).dropna()
    yy, ss = j["y"].to_numpy(int), j["s"].to_numpy(float)
    n_ev = int(yy.sum())
    out: dict[str, Any] = {"n": len(j), "n_pcr": n_ev, "n_rd": int(len(j) - n_ev),
                           "pcr_rate": round(n_ev / len(j), 3)}
    if n_ev < 3 or n_ev == len(j):
        out["note"] = "too few events"
        return out
    auc = roc_auc_score(yy, -ss)
    lo, hi = _boot_auc(yy, -ss, rng)
    out.update({"auroc": auc, "auroc_ci_low": lo, "auroc_ci_high": hi,
                "auprc": average_precision_score(yy, -ss), "auprc_baseline": n_ev / len(j)})
    z = pd.DataFrame({"score_z": (ss - ss.mean()) / ss.std(ddof=0)}, index=j.index)
    out.update({f"unadj_{k}": v for k, v in _logit(yy, z).items()})
    if er is not None:
        e = er.reindex(j.index)
        ok = e.notna().to_numpy()
        out["n_er_known"] = int(ok.sum())
        if n_ev / 2 >= 10 and ok.sum() > 10:
            Xa = z.loc[ok].assign(er_pos=e[ok].astype(float).to_numpy())
            out.update({f"er_adj_{k}": v for k, v in _logit(yy[ok], Xa).items()})
        else:
            out["er_adj_note"] = f"not fitted: {n_ev} events < 10 per variable (2 variables)"
        er_k = e[ok].astype(float).to_numpy()
        if 0 < er_k.sum() < len(er_k):
            out["score_vs_er_auroc"] = float(roc_auc_score(er_k, ss[ok]))
    return out


def run_clinical(cfg: ProjectConfig) -> dict[str, Any]:
    proc, tables, figs = cfg.path("processed"), cfg.path("tables"), cfg.path("figures")
    man, root = cfg.path("manifest"), cfg.root
    rng = np.random.default_rng(cfg.seed)
    locked = verify_lock(tables)          # MUST precede any GEO expression read
    probe_map = pd.read_csv(proc / "gpl96_probe_map.csv", dtype=str)
    probe_map["usable"] = probe_map["usable"].map({"True": True, "False": False})
    sym = pd.read_csv(proc / "gene_annotation.csv", index_col=0)["hgnc_symbol"]
    hallmark = read_gmt(require_in_manifest(man, "msigdb", "hallmark", root))
    g2m = {"G2M": hallmark["HALLMARK_G2M_CHECKPOINT"]}

    cohorts: dict[str, Cohort] = {}
    for acc in ("GSE25065", "GSE20271"):
        path = require_in_manifest(man, acc.lower(), "series_matrix", root)
        _, samples = parse_geo_series_matrix(path)
        samples = samples.set_index("geo_accession")
        genes, info = probes_to_genes(read_series_expression(path), probe_map)
        cohorts[acc] = Cohort(acc, samples.loc[genes.index], genes, info)

    # signatures mapped to symbols
    sigs = {d: g.assign(ensembl_gene_id=g["hgnc_symbol"]) for d, g in locked.groupby("drug")}

    # ridge comparator (cell lines only)
    expr_cl = pd.read_csv(proc / "expression_breast_log2tpm.csv.gz", index_col=0)
    gresp = pd.read_csv(proc / "response_gdsc2.csv", dtype={"model_id": str})
    common = set.intersection(*[set(c.expr.columns) for c in cohorts.values()])
    ridge_models, ridge_info = {}, []
    for drug in gresp["drug"].unique():
        tested = pd.read_csv(tables / f"{drug}_biomarkers.csv", index_col=0)
        genes = [g for g in tested.index if sym.get(g) in common]
        y = gresp[gresp["drug"] == drug].set_index("model_id")["ln_ic50"]
        X = expr_cl.loc[y.index, genes]
        Xz = ((X - X.mean()) / X.std(ddof=0).replace(0, 1)).to_numpy()
        model = RidgeCV(alphas=np.logspace(-1, 5, 40),
                        cv=KFold(5, shuffle=True, random_state=cfg.seed)).fit(Xz, y.to_numpy())
        ridge_models[drug] = (model, [sym[g] for g in genes])
        ridge_info.append({"drug": drug, "n_genes": len(genes), "alpha": float(model.alpha_),
                           "n_cell_lines": len(y)})
    pd.DataFrame(ridge_info).to_csv(tables / "clinical_ridge_comparator.csv", index=False)

    def scores_for(c: Cohort, idx: pd.Index, drug: str) -> dict[str, pd.Series]:
        E = c.expr.loc[idx]
        sig = sigs[drug]
        out = {"locked_signature": signature_score(E, sig)}
        m, gl = ridge_models[drug]
        Ez = (E[gl] - E[gl].mean()) / E[gl].std(ddof=0).replace(0, 1)
        out["ridge_predicted_ln_ic50"] = pd.Series(m.predict(Ez.to_numpy()), index=idx)
        out["proliferation_G2M_negated"] = -single_sample_scores(E, g2m, min_size=15)["G2M"]
        return out

    rows, coverage, plot_data = [], [], []
    for drug, sig in sigs.items():
        for acc, c in cohorts.items():
            coverage.append({"drug": drug, "accession": acc, "signature_genes": len(sig),
                             "matched_in_cohort": int(sig["hgnc_symbol"].isin(c.expr.columns)
                                                      .sum())})
    for acc, c in cohorts.items():
        s = c.samples
        if acc == "GSE25065":
            y = s["pathologic_response_pcr_rd"].map({"pCR": 1, "RD": 0})
            er = s["er_status_ihc"].map({"P": 1, "N": 0})
            subsets = {"all": y.index[y.notna()],
                       "Taxol-treated": y.index[y.notna() & (s["type_taxane"] == "Taxol")],
                       "ER+": y.index[y.notna() & (er == 1)],
                       "ER-": y.index[y.notna() & (er == 0)]}
        else:
            y = s["pcr or rd"].map({"pCR": 1, "RD": 0})
            er = s["er status"].map({"P": 1, "N": 0})
            arm = s["treatment received (1=fac, 2=t/fac)"]
            itt = s["randomized (1=fac, 2=t/fac)"]
            subsets = {"all": y.index[y.notna()],
                       "T/FAC received": y.index[y.notna() & (arm == "2")],
                       "FAC received": y.index[y.notna() & (arm == "1")],
                       "T/FAC randomised (ITT)": y.index[y.notna() & (itt == "2")],
                       "FAC randomised (ITT)": y.index[y.notna() & (itt == "1")],
                       "ER+": y.index[y.notna() & (er == 1)],
                       "ER-": y.index[y.notna() & (er == 0)]}
        for drug in sigs:
            for sub_name, idx in subsets.items():
                if acc == "GSE25065" and sub_name == "Taxol-treated" and drug != "paclitaxel":
                    continue
                if "received" in sub_name or "ITT" in sub_name:
                    if drug != "paclitaxel":
                        continue
                for sname, sc in scores_for(c, idx, drug).items():
                    res = evaluate(sc, y.loc[idx].astype(float), er if sub_name in
                                   ("all", "Taxol-treated") else None, rng)
                    rows.append({"accession": acc, "drug_signature": drug, "subset": sub_name,
                                 "score": sname, **res})
                    if sname == "locked_signature":
                        plot_data.append(pd.DataFrame({"accession": acc, "drug": drug,
                                                       "subset": sub_name, "score": sc,
                                                       "pcr": y.loc[idx],
                                                       "er": er.loc[idx]}))
        if acc == "GSE20271":
            idx = y.index[y.notna()]
            for label, armcol in (("treatment received", arm), ("ITT", itt)):
                sc = signature_score(c.expr.loc[idx], sigs["paclitaxel"])
                d = pd.DataFrame({"y": y.loc[idx].astype(int), "z": (sc - sc.mean()) / sc.std(),
                                  "tfac": (armcol.loc[idx] == "2").astype(float)})
                d["z_x_tfac"] = d["z"] * d["tfac"]
                m = sm.Logit(d["y"], sm.add_constant(d[["z", "tfac", "z_x_tfac"]])).fit(disp=0)
                rows.append({"accession": acc, "drug_signature": "paclitaxel",
                             "subset": f"interaction score x T/FAC ({label})",
                             "score": "locked_signature", "n": len(d), "n_pcr": int(d.y.sum()),
                             "interaction_or": float(np.exp(m.params["z_x_tfac"])),
                             "interaction_p": float(m.pvalues["z_x_tfac"])})

    res = pd.DataFrame(rows)
    res.to_csv(tables / "clinical_validation.csv", index=False)
    pd.DataFrame(coverage).to_csv(tables / "clinical_signature_coverage.csv", index=False)
    pd.DataFrame([{"accession": a, **c.info, "n_samples": c.expr.shape[0]}
                  for a, c in cohorts.items()]).to_csv(tables / "clinical_expression_qc.csv",
                                                       index=False)
    from .clinical_figures import clinical_figures

    clinical_figures(res, pd.concat(plot_data, ignore_index=True), figs)
    return {"results": res}
