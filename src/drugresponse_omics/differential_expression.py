"""Secondary analysis: sensitive vs resistant group comparison (protocol §3.4).

Groups are pre-specified quantiles of LN_IC50: bottom vs top tertile (primary cut) and
bottom vs top quartile (sensitivity cut). No other cut-offs are evaluated.
"""

from __future__ import annotations

import pandas as pd

from .statistics import bh_fdr, mannwhitney_many

CUTS = {"tertile": 1 / 3, "quartile": 1 / 4}


def define_groups(response: pd.Series, fraction: float) -> tuple[pd.Index, pd.Index]:
    """Sensitive = lowest ``fraction`` of response; resistant = highest ``fraction``."""
    k = int(round(len(response) * fraction))
    order = response.sort_values(kind="mergesort")
    return order.index[:k], order.index[-k:]


def sensitive_vs_resistant(expr: pd.DataFrame, response: pd.Series) -> pd.DataFrame:
    """Mann–Whitney resistant-vs-sensitive for each cut; BH-FDR within each cut."""
    out = []
    for name, frac in CUTS.items():
        sens, res = define_groups(response, frac)
        r = mannwhitney_many(expr, res, sens)
        r["fdr"] = bh_fdr(r["p_value"])
        out.append(r.add_prefix(f"de_{name}_"))
    return pd.concat(out, axis=1)
