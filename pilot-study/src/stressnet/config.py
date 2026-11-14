"""Study-level settings agreed with the PI. Change them here, not inside functions."""

from __future__ import annotations

from .gi import GIThreshold

# Costanzo et al. 2016 cut-offs (Science 353:aaf1420), both with p < 0.05.
THRESHOLDS = {
    "intermediate": GIThreshold("intermediate", neg_eps=0.08, pos_eps=0.08, p=0.05),
    "stringent": GIThreshold("stringent", neg_eps=0.12, pos_eps=0.16, p=0.05),
}

# Essential genes enter through TS alleles (ExN, ExE); the DAmP screen is not used.
GI_SCREENS = ("NxN", "ExN", "ExE")
GI_COLLAPSE = "any"  # gene pair is significant if any tested strain pair passes

# Acquired set = union of these Berry & Gasch Table S2 conditions (tunicamycin excluded).
ACQUIRED_CONDITIONS = ("NaCl", "HS", "DTT")
CATEGORIES = ("basal_only", "acquired_only", "both")

# Profile-similarity network edge cut-off used by Costanzo et al. 2016 (PCC > 0.2).
SIMILARITY_EDGE_PCC = 0.2

# Pleiotropy (option a): diversity of SGD GO-slim biological-process terms among a gene's
# GI partners, computed from negative interactions at each threshold.
PLEIOTROPY_SIGN = "negative"

SEED = 20261114
N_PERM = 10_000
N_BOOT = 2_000
N_BINS = 10
