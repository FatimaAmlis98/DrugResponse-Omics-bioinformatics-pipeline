"""Run every pre-specified test and write results. No figures, no interpretation.

Outputs
  results/statistics.csv            one row per permutation test
  results/covariate_comparison.csv  covariate differences between sets
  results/go_enrichment.csv         GO biological-process enrichment per set
  results/run_log.json              seed, settings, package versions, input checksums

Usage
  uv run python scripts/run_analysis.py              # full run (10,000 permutations)
  uv run python scripts/run_analysis.py --quick      # smoke run (200 permutations)
  uv run python scripts/run_analysis.py --rebuild    # rebuild data/processed first

The random seed is fixed in stressnet.config.SEED and each test gets a deterministic
sub-seed derived from it (logged per row in statistics.csv).
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.metadata as md
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from stressnet import config as C
from stressnet.covariates import compare_covariates
from stressnet.enrichment import GODag, go_enrichment, read_gaf
from stressnet.gi import within_set_similarity
from stressnet.ingest import parse_sgd_features
from stressnet.stats import matched_permutation_test, two_set_permutation_test

ROOT = Path(__file__).resolve().parents[1]
RAW, PROC, INTERIM, RES = (ROOT / "data" / "raw", ROOT / "data" / "processed", ROOT / "data" / "interim",
                           ROOT / "results")


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="200 permutations / 100 bootstraps (smoke test)")
    ap.add_argument("--rebuild", action="store_true", help="run scripts/build_dataset.py first")
    args = ap.parse_args()
    if args.rebuild or not (PROC / "gene_sets.csv").exists() or not (INTERIM / "similarity_gene.parquet").exists():
        subprocess.run([sys.executable, str(ROOT / "scripts" / "build_dataset.py")], check=True)
    n_perm, n_boot = (200, 100) if args.quick else (C.N_PERM, C.N_BOOT)
    RES.mkdir(exist_ok=True)
    seed_seq = np.random.SeedSequence(C.SEED)
    print(f"seed={C.SEED} n_perm={n_perm} n_boot={n_boot}", flush=True)

    gs = pd.read_csv(PROC / "gene_sets.csv", index_col=0)
    gim = pd.read_csv(PROC / "gi_metrics.csv", index_col=0)
    cov = pd.read_csv(PROC / "covariates.csv", index_col=0)
    sim = pd.read_parquet(INTERIM / "similarity_gene.parquet")
    data = gim.join(cov)

    background = gs.index[gs["analysis_background"]]
    sim_background = background[background.isin(sim.index)]
    sets = {c: gs.index[(gs["category"] == c) & gs["analysis_background"]] for c in C.CATEGORIES}
    sets["basal_all"] = gs.index[gs["basal"] & gs["analysis_background"]]
    sets["acquired_all"] = gs.index[gs["acquired"] & gs["analysis_background"]]
    one_set_names = ["basal_only", "acquired_only", "both", "basal_all", "acquired_all"]

    def sim_stat(g):
        return within_set_similarity(sim, g)

    plan = []  # (analysis, threshold, metric, statistic, set_a, set_b, covariate_name, background)
    for tname in C.THRESHOLDS:
        for sign in ("neg", "pos"):
            metric = f"{sign}_degree_{tname}"
            for cov_name in ("essential", "single_mutant_fitness_30C"):
                for s in one_set_names:
                    plan.append(("gi_degree", tname, metric, data[metric], s, None, cov_name, background))
                plan.append(("gi_degree", tname, metric, data[metric], "basal_only", "acquired_only", cov_name,
                             background))
        deg = f"neg_degree_{tname}"
        for s in one_set_names:
            plan.append(("within_set_similarity", tname, "global_profile_pcc", sim_stat, s, None, deg,
                         sim_background))
        plan.append(("within_set_similarity", tname, "global_profile_pcc", sim_stat, "basal_only",
                     "acquired_only", deg, sim_background))
        pl = f"pleiotropy_eff_terms_{tname}"
        for s in one_set_names:
            plan.append(("pleiotropy", tname, pl, data[pl], s, None, deg, background))
        plan.append(("pleiotropy", tname, pl, data[pl], "basal_only", "acquired_only", deg, background))

    child_seeds = seed_seq.spawn(len(plan))
    rows = []
    for i, ((analysis, tname, metric, stat, a, b, cov_name, bg), ss) in enumerate(zip(plan, child_seeds)):
        seed = int(ss.generate_state(1)[0])
        t0 = time.time()
        covariate = data[cov_name]
        if cov_name == "essential":
            covariate = covariate.astype(bool)
        if b is None:
            r = matched_permutation_test(sets[a], bg, stat, covariate=covariate, n_bins=C.N_BINS,
                                         n_perm=n_perm, n_boot=n_boot, seed=seed)
        else:
            r = two_set_permutation_test(sets[a], sets[b], stat, covariate=covariate, n_bins=C.N_BINS,
                                         n_perm=n_perm, n_boot=n_boot, seed=seed, background=bg)
        rows.append({"analysis": analysis, "threshold": tname, "metric": metric, "set_a": a,
                     "set_b": b if b else "matched_background", **r.as_dict()})
        print(f"[{i + 1}/{len(plan)}] {analysis} {tname} {metric} {a} vs {b or 'background'} | {cov_name} "
              f"p={r.p_value:.4g} ({time.time() - t0:.1f}s)", flush=True)
    stats = pd.DataFrame(rows)
    stats.to_csv(RES / "statistics.csv", index=False, float_format="%.6g")

    # covariate comparison (no permutation): basal_only vs acquired_only, and each vs rest
    ccols = ["essential", "essential_any_evidence", "log10_protein_abundance", "cai", "single_mutant_fitness_30C"] + \
        [c for c in cov.columns if c.startswith("pleiotropy_")]
    cc = [compare_covariates(cov[ccols].assign(essential=cov["essential"].astype(float),
                                               essential_any_evidence=cov["essential_any_evidence"].astype(float)),
                             sets["basal_only"], sets["acquired_only"], label_a="basal_only", label_b="acquired_only")]
    for s in C.CATEGORIES:
        rest = background.difference(sets[s])
        cc.append(compare_covariates(cov[ccols].astype(float), sets[s], rest, label_a=s,
                                     label_b="rest_of_background"))
    pd.concat(cc, ignore_index=True).to_csv(RES / "covariate_comparison.csv", index=False, float_format="%.6g")

    # GO enrichment (biological process), background = analysis background
    feat = parse_sgd_features(RAW / "sgd" / "SGD_features.tab")
    sgd2orf = dict(zip(feat["sgdid"], feat["feature_name"]))
    ann = read_gaf(RAW / "sgd" / "gene_association.sgd.gaf.gz", sgd2orf)
    dag = GODag.from_obo(RAW / "sgd" / "go-basic.obo")
    go = []
    for s in C.CATEGORIES:
        e = go_enrichment(sets[s], background, ann, dag, aspect="P", min_size=5, max_size=500)
        e.insert(0, "set", s)
        go.append(e)
    pd.concat(go, ignore_index=True).to_csv(RES / "go_enrichment.csv", index=False, float_format="%.6g")

    pkgs = ["numpy", "pandas", "scipy", "statsmodels", "pyarrow", "stressnet"]
    log = {
        "run_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seed": C.SEED, "n_perm": n_perm, "n_boot": n_boot, "n_bins": C.N_BINS, "quick": args.quick,
        "thresholds": {k: vars(v) for k, v in C.THRESHOLDS.items()}, "gi_screens": C.GI_SCREENS,
        "gi_collapse": C.GI_COLLAPSE, "acquired_conditions": C.ACQUIRED_CONDITIONS,
        "pleiotropy_sign": C.PLEIOTROPY_SIGN,
        "set_sizes_in_background": {k: len(v) for k, v in sets.items()},
        "background_size": len(background), "similarity_background_size": len(sim_background),
        "python": platform.python_version(), "packages": {p: md.version(p) for p in pkgs},
        "processed_sha256": {p.name: sha256(p) for p in sorted(PROC.glob("*.csv"))},
        "raw_manifest_sha256": sha256(RAW / "MANIFEST.tsv"),
    }
    (RES / "run_log.json").write_text(json.dumps(log, indent=2))
    print(f"wrote {RES / 'statistics.csv'} ({len(stats)} tests)")


if __name__ == "__main__":
    main()
