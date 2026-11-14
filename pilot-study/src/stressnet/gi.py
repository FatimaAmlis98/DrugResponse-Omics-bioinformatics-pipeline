"""Genetic-interaction (GI) network metrics.

Input convention for pairwise data: a DataFrame with columns
``gene_a, gene_b, eps, p`` where genes are systematic ORF names (one row per tested
strain pair; a gene may be represented by several alleles/strains).

All thresholds are parameters. Collapse from strain pairs to gene pairs is explicit:

* ``collapse="any"``    a gene pair is significant if any tested strain pair passes.
* ``collapse="best_p"`` take the single strain-pair measurement with the smallest p-value
  for each gene pair, then apply the thresholds to it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import sparse

SIGNS = ("negative", "positive")
COLLAPSE = ("any", "best_p")


@dataclass(frozen=True)
class GIThreshold:
    """A named significance threshold. ``neg_eps`` and ``pos_eps`` are magnitudes."""

    name: str
    neg_eps: float
    pos_eps: float
    p: float

    def eps_for(self, sign: str) -> float:
        return self.neg_eps if sign == "negative" else self.pos_eps


def _encode(pairs: pd.DataFrame):
    genes = pd.Index(pd.unique(np.concatenate([pairs["gene_a"].to_numpy(), pairs["gene_b"].to_numpy()])))
    a = genes.get_indexer(pairs["gene_a"].to_numpy()).astype(np.int64)
    b = genes.get_indexer(pairs["gene_b"].to_numpy()).astype(np.int64)
    keep = a != b  # self pairs (same gene, two alleles) are not interactions between genes
    lo, hi = np.minimum(a, b)[keep], np.maximum(a, b)[keep]
    key = lo * len(genes) + hi
    return genes, key, keep


def _is_sig(eps: np.ndarray, p: np.ndarray, sign: str, eps_threshold: float, p_threshold: float):
    if sign not in SIGNS:
        raise ValueError(f"sign must be one of {SIGNS}")
    if eps_threshold < 0:
        raise ValueError("eps_threshold is a magnitude and must be >= 0")
    with np.errstate(invalid="ignore"):
        if sign == "negative":
            return (eps < -eps_threshold) & (p < p_threshold)
        return (eps > eps_threshold) & (p < p_threshold)


def gene_pair_table(pairs: pd.DataFrame, sign: str, eps_threshold: float, p_threshold: float,
                    collapse: str = "any") -> pd.DataFrame:
    """One row per tested unordered gene pair with a boolean ``significant`` column."""
    if collapse not in COLLAPSE:
        raise ValueError(f"collapse must be one of {COLLAPSE}")
    genes, key, keep = _encode(pairs)
    eps = pairs["eps"].to_numpy(dtype=float)[keep]
    p = pairs["p"].to_numpy(dtype=float)[keep]
    if collapse == "any":
        sig = _is_sig(eps, p, sign, eps_threshold, p_threshold)
        df = pd.DataFrame({"key": key, "sig": sig}).groupby("key", sort=False)["sig"].any()
        ukey, usig = df.index.to_numpy(), df.to_numpy()
    else:
        order = np.lexsort((np.nan_to_num(p, nan=np.inf), key))
        k_sorted = key[order]
        first = np.r_[True, k_sorted[1:] != k_sorted[:-1]]
        sel = order[first]
        ukey = key[sel]
        usig = _is_sig(eps[sel], p[sel], sign, eps_threshold, p_threshold)
    n = len(genes)
    return pd.DataFrame({"gene_a": genes[ukey // n], "gene_b": genes[ukey % n], "significant": usig})


def gi_degree(pairs: pd.DataFrame, sign: str, eps_threshold: float, p_threshold: float,
              collapse: str = "any") -> pd.DataFrame:
    """Per-gene GI degree for one sign.

    Returns a DataFrame indexed by ORF with columns ``degree`` (number of distinct partner
    genes with a significant interaction of that sign), ``n_tested`` (number of distinct
    partner genes tested) and ``degree_frac`` (= degree / n_tested).
    """
    gp = gene_pair_table(pairs, sign, eps_threshold, p_threshold, collapse)
    both = pd.concat([gp[["gene_a", "significant"]].rename(columns={"gene_a": "gene"}),
                      gp[["gene_b", "significant"]].rename(columns={"gene_b": "gene"})])
    out = both.groupby("gene")["significant"].agg(degree="sum", n_tested="size")
    out["degree"] = out["degree"].astype(int)
    out["degree_frac"] = out["degree"] / out["n_tested"]
    out.index.name = "orf"
    return out


def significant_edges(pairs: pd.DataFrame, sign: str, eps_threshold: float, p_threshold: float,
                      collapse: str = "any") -> pd.DataFrame:
    gp = gene_pair_table(pairs, sign, eps_threshold, p_threshold, collapse)
    return gp.loc[gp["significant"], ["gene_a", "gene_b"]].reset_index(drop=True)


def partner_process_diversity(edges: pd.DataFrame, gene_terms: pd.DataFrame) -> pd.DataFrame:
    """Pleiotropy, option (a): diversity of biological processes among a gene's GI partners.

    ``edges``: significant gene pairs (gene_a, gene_b).
    ``gene_terms``: (orf, term) annotations, e.g. GO-slim biological-process terms.

    Returns per gene: ``n_partners``, ``n_partners_annotated``, ``pleiotropy_n_terms`` (number
    of distinct terms annotated to at least one partner) and ``pleiotropy_eff_terms``
    (exp of the Shannon entropy of the term distribution over partner annotations, i.e. the
    effective number of processes; less sensitive to degree than the raw count).
    """
    und = pd.concat([edges.rename(columns={"gene_a": "gene", "gene_b": "partner"}),
                     edges.rename(columns={"gene_b": "gene", "gene_a": "partner"})], ignore_index=True)
    n_part = und.groupby("gene")["partner"].nunique()
    gt = gene_terms.rename(columns={"orf": "partner"})[["partner", "term"]].drop_duplicates()
    m = und.merge(gt, on="partner", how="inner")
    n_ann = m.groupby("gene")["partner"].nunique()
    n_terms = m.groupby("gene")["term"].nunique()
    counts = m.groupby(["gene", "term"]).size()

    def _eff(s: pd.Series) -> float:
        q = s.to_numpy(dtype=float) / s.sum()
        return float(np.exp(-(q * np.log(q)).sum()))

    eff = counts.groupby(level=0).apply(_eff)
    out = pd.DataFrame({"n_partners": n_part}).join(
        pd.DataFrame({"n_partners_annotated": n_ann, "pleiotropy_n_terms": n_terms,
                      "pleiotropy_eff_terms": eff}), how="left")
    out[["n_partners_annotated", "pleiotropy_n_terms"]] = (
        out[["n_partners_annotated", "pleiotropy_n_terms"]].fillna(0).astype(int))
    out.index.name = "orf"
    return out


# --------------------------------------------------------------------------- similarity


def collapse_similarity(matrix: np.ndarray, row_orfs, col_orfs) -> pd.DataFrame:
    """Collapse a strain x strain profile-similarity matrix to gene x gene by averaging all
    non-missing allele-pair values. The gene-level diagonal is set to NaN."""
    row_orfs, col_orfs = np.asarray(row_orfs), np.asarray(col_orfs)
    genes = pd.Index(sorted(set(row_orfs) | set(col_orfs)))
    ri, ci = genes.get_indexer(row_orfs), genes.get_indexer(col_orfs)
    R = sparse.csr_matrix((np.ones(len(ri)), (ri, np.arange(len(ri)))), shape=(len(genes), len(ri)))
    C = sparse.csr_matrix((np.ones(len(ci)), (ci, np.arange(len(ci)))), shape=(len(genes), len(ci)))
    M = np.asarray(matrix, dtype=np.float64)
    ok = ~np.isnan(M)
    total = np.asarray((R @ np.where(ok, M, 0.0)) @ C.T)
    count = np.asarray((R @ ok.astype(np.float64)) @ C.T)
    with np.errstate(invalid="ignore", divide="ignore"):
        g = total / count
    g[count == 0] = np.nan
    np.fill_diagonal(g, np.nan)
    return pd.DataFrame(g.astype(np.float32), index=genes, columns=genes)


def _positions(sim: pd.DataFrame, genes) -> np.ndarray:
    idx = sim.index.get_indexer(np.asarray(list(genes), dtype=object))
    return idx[idx >= 0]


def within_set_similarity(sim: pd.DataFrame, genes) -> float:
    """Mean pairwise profile similarity among ``genes`` (genes absent from the matrix are
    ignored). Duplicate genes are allowed (as in bootstrap resamples); pairs of a gene with
    itself are excluded. Returns NaN if fewer than one valid pair."""
    idx = _positions(sim, genes)
    if len(idx) < 2:
        return float("nan")
    sub = sim.to_numpy()[np.ix_(idx, idx)].astype(np.float64)
    # mask same-gene pairs (covers the diagonal and duplicates); the matrix is symmetric, so
    # the mean over all off-diagonal cells equals the mean over unordered pairs
    sub[idx[:, None] == idx[None, :]] = np.nan
    ok = ~np.isnan(sub)
    n = ok.sum()
    return float(np.where(ok, sub, 0.0).sum() / n) if n else float("nan")


def mean_similarity_to_set(sim: pd.DataFrame, reference) -> pd.Series:
    """For every gene in ``sim``, its mean similarity to the genes in ``reference``
    (excluding itself)."""
    idx = np.unique(_positions(sim, reference))
    sub = sim.to_numpy()[:, idx].astype(np.float64)
    if len(idx) == 0:
        return pd.Series(np.nan, index=sim.index)
    ok = ~np.isnan(sub)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(ok, sub, 0.0).sum(axis=1) / ok.sum(axis=1)
    return pd.Series(mean, index=sim.index)


def similarity_degree(sim: pd.DataFrame, threshold: float) -> pd.Series:
    """Number of genes whose profile similarity with the gene exceeds ``threshold``."""
    with np.errstate(invalid="ignore"):
        return pd.Series((sim.to_numpy() > threshold).sum(axis=1), index=sim.index)
