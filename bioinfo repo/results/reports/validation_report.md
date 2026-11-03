# Phase 6: cross-screen replication report (GDSC2 → CTRP v2)

**Date:** 2026-11-03. **Status: COMPLETED.**
**Command:** `drugresponse-omics validate` (`src/drugresponse_omics/validation.py`).

- The metrics were pre-registered before any CTRP–expression association (commit `64cfc43`).
- The locked signatures (SHA256 `080e5a7e…`) and Phase 4/5 discovery tables were used unchanged.

> **This is cross-screen replication, not independent biological validation.**
> - **Overlap:** of the 34 (paclitaxel) and 36 (doxorubicin) CTRP breast lines, 29 and 30 are GDSC2 discovery lines.
> - **Same expression:** every line uses the **same** CMP expression profile in both screens.
> - **What agreement shows:** that two drug-response assays rank the same cell lines similarly, given identical expression data.
> - **Epirubicin:** replicated against CTRP **doxorubicin** (within-class, cross-compound).

## 1. Numbers available for replication

| | Paclitaxel | Epirubicin → CTRP doxorubicin |
|---|---|---|
| Discovery-supported genes (locked signature) | 50 | 50 |
| Measurable in CTRP | 50 | 50 |
| Genes tested | 5,000 | 5,000 |
| CTRP lines: all / shared / CTRP-only | 34 / 29 / 5 | 36 / 30 / 6 |

CTRP-only sets have n < 8, so they are reported descriptively only (signature ρ = 0.80 for paclitaxel with n = 5, and 0.77 for doxorubicin with n = 6; no inference).

## 2. Results: primary outcome = CTRP full-range AUC, all CTRP lines (`results/tables/ctrp_validation.csv`)

| Metric | Paclitaxel | Epirubicin → doxorubicin |
|---|---|---|
| **Gene:** Spearman r of discovery vs CTRP effects (5,000 genes) | **0.63** (p < 1e-300) | **0.54** |
| **Gene:** signature genes with the same sign | 49/50 (binomial p < 1e-13) | 48/50 |
| **Gene:** genes at CTRP FDR < 0.10 / of which signature genes with same sign | 200 / 19 | 13 / 1 |
| **Signature score vs CTRP AUC** (one-sided) | **ρ = 0.64, p = 2e-5** | **ρ = 0.61, p = 4.5e-5** |
| **Hallmark:** r of effects (50 sets) | 0.49 | 0.46 |
| **Hallmark:** supported sets with the same sign | 10/10 | 8/10 (p = 0.055) |
| **Reactome:** r / same sign | 0.58 / 9/10 | 0.49 / 10/10 |
| **GO:BP:** r / same sign | 0.54 / 10/10 | 0.39 / 10/10 |
| **GSEA:** Spearman of Hallmark NES, discovery vs CTRP | 0.30 (p = 0.039) | 0.19 (p = 0.21) |
| **GSEA:** discovery FDR < 0.25 sets with the same NES sign in CTRP (and CTRP FDR < 0.25) | 10/13 (6) | 12/17 (5) |

- **Shared lines only:** nearly identical (gene r 0.65 / 0.57; signature ρ 0.60 / 0.53).
- **GDSC2-shared dose range** (secondary outcome): also similar (gene r 0.65 / 0.52; signature ρ 0.65 / 0.54).

Full per-feature results:
- `biomarker_replication.csv`
- `pathway_replication.csv`
- `signature_replication.csv`
- `gsea_replication.csv`
- `{drug}_ctrp_gsea_hallmark.csv`

### Replicated named features (paclitaxel, all lines, full-range AUC)
- Estrogen response late and early: discovery effect +0.37 / +0.32 → CTRP ρ +0.45 / +0.47.
- Wnt/β-catenin: −0.41 → −0.62.
- mTORC1: −0.36 → −0.26.

For epirubicin → doxorubicin: estrogen response early/late (+0.35 / +0.33 → +0.52 / +0.48), p53 pathway (+0.45 → +0.25) and apical surface (+0.35 → +0.21).

## 3. Interpretation

1. **Discovery associations replicate strongly across the two screens, at every level.** The locked 50-gene signatures, fixed before CTRP was examined, rank CTRP lines with ρ ≈ 0.6 for both drugs.
2. **This replication is subject to three caveats, which Phase 7 addresses in part:**
   - **Shared lines and shared expression:** see the note at the top.
   - **Shared subtype structure:** luminal lines are more resistant in both screens (Phase 4). Signature genes include ER-pathway genes, and the estrogen-response sets replicate most strongly. Part of the replication is therefore *subtype composition replicating*, not drug-specific biology. Phase 7 tests replication within subtype-restricted and TN-adjusted analyses.
   - **Cross-compound for epirubicin:** the agreement with CTRP doxorubicin says the anthracycline class behaves consistently. It does not show that epirubicin-specific findings replicated.
3. **Gene vs pathway (H1), point estimates only:** gene-level effect agreement (r = 0.63 / 0.54) is **higher** than Hallmark pathway agreement (0.49 / 0.46). Reactome and GO:BP fall between (0.39–0.58).
   - **This is the opposite of the H1 direction.** The pre-registered inference (Δ with bootstrap CI and a size-matched random-set null) is run in Phase 7.
   - Note the comparison is not like-for-like: r is computed over 5,000 genes vs 50 sets, so the pathway estimate is far less precise.
4. **Global shift in CTRP pathway correlations.** For paclitaxel, 76 % of Hallmark single-sample scores correlate negatively with CTRP AUC (median ρ = −0.25), whereas discovery effects are centred near 0 (median −0.01). For doxorubicin the shift is smaller (median −0.05).
   - Spearman r across features is unaffected by such a shift, but sign concordance for positive-effect sets is lowered.
   - A broad, sample-level expression axis associated with CTRP paclitaxel response is the likely explanation (e.g. proliferation, cf. Phase 5 and Hafner 2016). It is noted, not resolved.
5. **GSEA-level replication is weaker** than single-sample replication (NES correlation 0.30 / 0.19). Prerank NES is a noisier summary at these sample sizes.

## 4. Deviations
- The project brief names the file `ctpr_validation.csv`, which appears to be a typo; the file is named **`ctrp_validation.csv`**.
- Additional tables `signature_replication.csv` and `gsea_replication.csv` hold the signature- and GSEA-level metrics.

## 5. Figures
- `biomarker_replication_scatter`: per drug,
  - discovery effect vs CTRP ρ for 5,000 genes, with signature genes highlighted;
  - the same for 50 Hallmark scores, with discovery-supported sets outlined;
  - locked signature score vs CTRP AUC.
- `discovery_validation_comparison`: effect-correlation r and sign concordance by feature level (gene, Hallmark, Reactome, GO:BP), drug and line set. These are point estimates; the footer says so.

## 6. Tests
40 tests pass. New ones cover the signature score formula, the sign-concordance binomial test, and planted-signal replication.
