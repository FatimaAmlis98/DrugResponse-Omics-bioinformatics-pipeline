"""Loaders that turn raw downloaded files into tidy tables keyed by systematic ORF.

Each loader reads only from ``data/raw`` paths passed in by the caller.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .ids import IdMapper, orf_from_costanzo_strain

GI_FILES = {"NxN": "SGA_NxN.txt", "ExN": "SGA_ExN.txt", "ExE": "SGA_ExE.txt"}


def costanzo_strain_table(path: Path) -> pd.DataFrame:
    """strain_ids_and_single_mutant_fitness.xlsx -> strain_id, orf_source, allele, smf_26, smf_30."""
    df = pd.read_excel(path, dtype={"Strain ID": str, "Systematic gene name": str})
    df = df.rename(columns={"Strain ID": "strain_id", "Systematic gene name": "orf_source",
                            "Allele/Gene name": "allele", "Single mutant fitness (26°)": "smf_26",
                            "Single mutant fitness (30°)": "smf_30"})
    return df[["strain_id", "orf_source", "allele", "smf_26", "smf_30"]]


def load_costanzo_pairs(extracted_dir: Path, mapper: IdMapper, strains: pd.DataFrame,
                        screens=("NxN", "ExN", "ExE")) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read the pairwise SGA files (DAmP file is not read) and map strains to current ORFs.

    Returns (pairs, strain_map). ``pairs`` columns: query_strain, array_strain, gene_a,
    gene_b, eps, p, screen, arraytype. Rows whose strains do not map to an ORF are removed
    and reported in ``strain_map`` (mapping_status != exact/alias/standard_name).
    """
    usecols = [0, 2, 4, 5, 6]
    names = ["query_strain", "array_strain", "arraytype", "eps", "p"]
    frames = []
    for s in screens:
        df = pd.read_csv(Path(extracted_dir) / GI_FILES[s], sep="\t", usecols=usecols, header=0, names=names,
                         dtype={"query_strain": "category", "array_strain": "category", "arraytype": "category",
                                "eps": np.float32, "p": np.float64}, engine="c")
        df["screen"] = s
        frames.append(df)
    pairs = pd.concat(frames, ignore_index=True)
    for c in ("query_strain", "array_strain", "arraytype", "screen"):
        pairs[c] = pairs[c].astype("category")

    all_strains = pd.unique(np.concatenate([pairs["query_strain"].cat.categories.to_numpy(),
                                            pairs["array_strain"].cat.categories.to_numpy()]))
    src = dict(zip(strains["strain_id"], strains["orf_source"]))
    smap = pd.DataFrame({"strain_id": all_strains})
    smap["orf_source"] = [src.get(s) or orf_from_costanzo_strain(s) for s in smap["strain_id"]]
    m = mapper.map_many(smap["orf_source"])
    smap = pd.concat([smap, m.drop(columns="source_id")], axis=1)
    lookup = dict(zip(smap["strain_id"], smap["orf"]))
    pairs["gene_a"] = pairs["query_strain"].map(lookup).astype(object)
    pairs["gene_b"] = pairs["array_strain"].map(lookup).astype(object)
    ok = pairs["gene_a"].notna() & pairs["gene_b"].notna()
    pairs = pairs.loc[ok].reset_index(drop=True)
    pairs["gene_a"] = pairs["gene_a"].astype("category")
    pairs["gene_b"] = pairs["gene_b"].astype("category")
    return pairs, smap


def load_similarity_matrix(path: Path, mapper: IdMapper) -> tuple[np.ndarray, list[str], list[str], pd.DataFrame]:
    """Costanzo Data File S3 matrix: 2 header rows (allele, ORF) and 2 label columns.
    Returns (values, row_orfs, col_orfs, mapping report)."""
    with open(path) as fh:
        fh.readline()  # row 1: allele names (not used)
        h2 = fh.readline().rstrip("\n").split("\t")
    col_src = h2[2:]
    body = pd.read_csv(path, sep="\t", header=None, skiprows=2, dtype={0: str, 1: str}, na_values=["NaN"],
                       engine="c")
    row_src = body[1].tolist()
    vals = body.iloc[:, 2:].to_numpy(dtype=np.float32)
    if vals.shape != (len(row_src), len(col_src)):
        raise ValueError(f"unexpected similarity matrix shape {vals.shape}")
    rep = mapper.map_many(sorted(set(row_src) | set(col_src)))
    lk = dict(zip(rep["source_id"], rep["orf"]))
    rows = [lk.get(r) for r in row_src]
    cols = [lk.get(c) for c in col_src]
    rk = np.array([r is not None for r in rows])
    ck = np.array([c is not None for c in cols])
    vals = vals[np.ix_(rk, ck)]
    return vals, [r for r in rows if r], [c for c in cols if c], rep


def berry_gasch_screened(path: Path) -> pd.DataFrame:
    """Genes measured in Berry & Gasch Table S5 (homozygous/heterozygous and DAmP pools)."""
    out = []
    for sheet, lib in (("Hom-Het COMPILATION", "deletion"), ("DaMP COMPILATION", "DAmP")):
        df = pd.read_excel(path, sheet_name=sheet, dtype={"YORF": str})
        ids = df["YORF"].dropna().astype(str).str.strip()
        has = df.drop(columns="YORF").notna().any(axis=1).reindex(ids.index)
        ids = ids[has.to_numpy()]
        ids = ids.str.replace(r"_DAMP$", "", regex=True, case=False)
        out.append(pd.DataFrame({"source_id": ids.to_numpy(), "library": lib}))
    return pd.concat(out, ignore_index=True).drop_duplicates()


def sgd_essential(phenotype_path: Path) -> pd.DataFrame:
    """Essentiality from SGD phenotype_data.tab: null-allele 'inviable' annotations.

    ``essential``: from the systematic deletion collection ("systematic mutation set"
    experiment types). ``essential_any``: from any experiment type."""
    cols = ["feature_name", "feature_type", "gene_name", "sgdid", "reference", "experiment_type",
            "mutant_type", "allele", "strain_background", "phenotype", "chemical", "condition",
            "details", "reporter"]
    ph = pd.read_csv(phenotype_path, sep="\t", header=None, names=cols, dtype=str, quoting=3,
                     usecols=["feature_name", "experiment_type", "mutant_type", "phenotype"])
    inv = ph[(ph["mutant_type"] == "null") & (ph["phenotype"].str.strip() == "inviable")]
    sys_ = inv[inv["experiment_type"].fillna("").str.contains("systematic mutation set")]
    return _ess_frame(set(sys_["feature_name"]), set(inv["feature_name"]))


def _ess_frame(sys_set: set, any_set: set) -> pd.DataFrame:
    genes = sorted(any_set | sys_set)
    return pd.DataFrame({"orf": genes, "essential": [g in sys_set for g in genes],
                         "essential_any": [g in any_set for g in genes]})


def paxdb_abundance(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", comment="#", header=None, names=["string_id", "abundance_ppm"])
    df["orf"] = df["string_id"].str.replace(r"^4932\.", "", regex=True)
    return df[["orf", "abundance_ppm"]]


def sgd_protein_properties(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype={"ORF": str})
    return df.rename(columns={"ORF": "orf", "CAI": "cai", "Protein Length": "protein_length"})[
        ["orf", "cai", "protein_length"]]


def sgd_go_slim(path: Path, aspect: str = "P",
                exclude_terms=("biological process", "molecular function", "cellular component", "other")) -> pd.DataFrame:
    cols = ["orf", "gene", "sgdid", "aspect", "term", "go_id", "feature_type"]
    df = pd.read_csv(path, sep="\t", header=None, names=cols, dtype=str, quoting=3)
    df = df[(df["aspect"] == aspect) & ~df["term"].isin(set(exclude_terms))]
    return df[["orf", "term", "go_id"]].drop_duplicates()
