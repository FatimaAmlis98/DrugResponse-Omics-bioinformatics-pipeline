"""Cell-line subtype annotation.

Primary source: Dai et al. 2017 (J Cancer, PMC5665029) Table 1, literature-based subtypes
for 84 breast cancer cell lines: LA, LB, H, TNA, TNB.

Pre-registered use (protocol §3.3, amendment 2026-11-03):
* Analysis grouping is 3-level: Luminal (LA, LB), HER2 (H), TN (TNA, TNB).
* Lines absent from Dai 2017 get a DERIVED label from a nearest-centroid classifier on
  standardised marker genes, trained only on Dai-labelled lines (no response data used).
  Leave-one-out accuracy is reported. Derived labels are flagged as such.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

from .harmonization import map_names_tiered

DAI_TO_GROUP = {"LA": "Luminal", "LB": "Luminal", "H": "HER2", "TNA": "TN", "TNB": "TN"}
MARKER_GENES = ["ESR1", "PGR", "ERBB2", "GATA3", "KRT5", "VIM"]


def parse_dai2017_table1(xml_path: Path) -> pd.DataFrame:
    """Return Dai 2017 Table 1 as a DataFrame (one row per cell line)."""
    root = ET.parse(xml_path).getroot()
    tables = [t for t in root.iter("table-wrap") if t.get("id") == "T1"]
    if len(tables) != 1:
        raise ValueError(f"Table 1 not found uniquely in {xml_path}")

    def text(e: ET.Element) -> str:
        return " ".join("".join(e.itertext()).split())

    rows = [[text(c) for c in tr] for tr in tables[0].iter("tr")]
    header, body = rows[0], [r for r in rows[1:] if len(r) == len(rows[0])]
    df = pd.DataFrame(body, columns=header)
    df = df.rename(columns={"Cell lines": "cell_line", "BRCA1Mutation": "BRCA1",
                            "Subtype": "dai_subtype", "Source": "dai_source"})
    unknown = set(df["dai_subtype"]) - set(DAI_TO_GROUP)
    if unknown:
        raise ValueError(f"Unexpected Dai 2017 subtype codes: {unknown}")
    return df


def map_dai_to_models(dai: pd.DataFrame, models: pd.DataFrame, tiers) -> pd.DataFrame:
    """Attach CMP model IDs to Dai 2017 rows (tiered name matching)."""
    m = map_names_tiered(dai["cell_line"], models, id_col="model_id", tiers=tiers,
                         source_label="Dai2017")
    return dai.merge(m[["source_id", "reference_id", "match_method"]],
                     left_on="cell_line", right_on="source_id", how="left").drop(
        columns="source_id").rename(columns={"reference_id": "model_id"})


def _standardise(x: pd.DataFrame) -> pd.DataFrame:
    return (x - x.mean()) / x.std(ddof=0).replace(0, 1)


def nearest_centroid_labels(markers: pd.DataFrame, labels: pd.Series) -> tuple[pd.Series,
                                                                              float]:
    """Predict a group for every row of ``markers``; return predictions and LOO accuracy.

    ``labels`` covers the training rows (Dai-labelled). Markers are z-scored across all
    rows (an unsupervised step using expression only).
    """
    z = _standardise(markers)
    train = labels.dropna()
    train = train[train.index.isin(z.index)]

    def predict(train_idx: pd.Index, rows: pd.Index) -> pd.Series:
        cents = z.loc[train_idx].groupby(train.loc[train_idx]).mean()
        d = ((z.loc[rows].to_numpy()[:, None, :] - cents.to_numpy()[None]) ** 2).sum(-1)
        return pd.Series(cents.index[np.argmin(d, axis=1)], index=rows)

    loo_hits = []
    for idx in train.index:
        others = train.index.drop(idx)
        loo_hits.append(predict(others, pd.Index([idx])).iloc[0] == train.loc[idx])
    acc = float(np.mean(loo_hits)) if loo_hits else float("nan")
    return predict(train.index, z.index), acc


def build_subtype_table(dai_xml: Path, models: pd.DataFrame, expr: pd.DataFrame,
                        symbols: pd.Series, tiers) -> tuple[pd.DataFrame, dict[str, float]]:
    """Subtype table for every model in ``expr`` (Dai label or derived label)."""
    dai = map_dai_to_models(parse_dai2017_table1(dai_xml), models, tiers)
    dai = dai[dai["model_id"].fillna("") != ""].drop_duplicates("model_id")
    sym_to_ens = {s: e for e, s in symbols.items()}
    missing = [g for g in MARKER_GENES if g not in sym_to_ens]
    if missing:
        raise ValueError(f"Marker genes missing from expression: {missing}")
    markers = expr[[sym_to_ens[g] for g in MARKER_GENES]].set_axis(MARKER_GENES, axis=1)
    labels = dai.set_index("model_id")["dai_subtype"].map(DAI_TO_GROUP)
    pred, acc = nearest_centroid_labels(markers, labels)

    out = pd.DataFrame(index=expr.index)
    out["model_name"] = out.index.map(models.set_index("model_id")["model_name"])
    d = dai.set_index("model_id")
    out["dai2017_subtype"] = out.index.map(d["dai_subtype"])
    out["dai2017_ER"] = out.index.map(d["ER"])
    out["dai2017_PR"] = out.index.map(d["PR"])
    out["dai2017_HER2"] = out.index.map(d["HER2"])
    out["subtype_group"] = out["dai2017_subtype"].map(DAI_TO_GROUP)
    out["subtype_source"] = np.where(out["subtype_group"].notna(), "Dai2017", "derived")
    out["derived_prediction"] = pred
    out.loc[out["subtype_group"].isna(), "subtype_group"] = pred
    out = pd.concat([out, markers.add_prefix("expr_")], axis=1)
    agree = (out.loc[out["subtype_source"] == "Dai2017", "derived_prediction"]
             == out.loc[out["subtype_source"] == "Dai2017", "subtype_group"]).mean()
    stats = {"n_models": len(out), "n_dai2017": int((out["subtype_source"] == "Dai2017").sum()),
             "n_derived": int((out["subtype_source"] == "derived").sum()),
             "classifier_loo_accuracy": round(acc, 3),
             "classifier_resubstitution_agreement": round(float(agree), 3)}
    return out, stats
