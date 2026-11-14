"""Bootstrap confidence intervals that resample biological replicates, never cells."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np


def replicate_bootstrap_ci(
    groups: dict[str, np.ndarray],
    statistic: Callable[[dict[str, np.ndarray]], float],
    n_boot: int = 2000,
    alpha: float = 0.05,
    seed: int = 0,
    min_replicates: int = 2,
) -> tuple[float, float, float]:
    """Percentile CI for ``statistic`` by resampling replicate units within each group.

    ``groups`` maps a group name to an array whose first axis indexes biological replicates
    (e.g. pseudobulk profiles or tumours). Each bootstrap draws replicates with replacement
    within every group. Raises ValueError if any group has fewer than ``min_replicates``
    replicates: with n=1 there is no replicate-level uncertainty to estimate.
    """
    for name, arr in groups.items():
        if len(arr) < min_replicates:
            raise ValueError(
                f"group '{name}' has {len(arr)} replicate(s); replicate-level bootstrap needs >= {min_replicates}"
            )
    rng = np.random.default_rng(seed)
    point = float(statistic(groups))
    draws = np.empty(n_boot)
    for b in range(n_boot):
        sample = {k: v[rng.integers(0, len(v), len(v))] for k, v in groups.items()}
        draws[b] = statistic(sample)
    finite = draws[np.isfinite(draws)]
    if finite.size < 0.9 * n_boot:
        raise ValueError("statistic was undefined in more than 10% of bootstrap draws")
    lo, hi = np.quantile(finite, [alpha / 2, 1 - alpha / 2])
    return point, float(lo), float(hi)
