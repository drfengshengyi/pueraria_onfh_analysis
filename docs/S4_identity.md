# Supplementary Table S4. Identity-marker audit and arterial-gate sensitivity

## Design and analysis units

The audit used the frozen 2,437 main-analysis cells from six ONFH donors, fixed LODO identities and P3 usage. The marker list and the single stricter arterial rule were written before the count-matrix audit. Detection means an original integer count >0; expression means log1p(count × 10,000 / all-gene cell total), averaged across all retained cells including zeros. No identities or NMF programs were refitted. Donors remain the reporting unit for association summaries.

SEMA3G/GJA4/BMX and the five lymphatic markers were included in the original identity rules. These are within-rule descriptive checks. Other literature markers provide complementary expression context, not independent anatomical labels. The supplied inputs contained only the original author's endothelial boolean, not detailed ACKR1 or R/H/L labels. The boolean crosswalk is reported without inventing subtype labels. These fixed LODO identities differ from the full-data reference labels summarized in Figure 1.

## Prespecified sensitivity

The stricter subset required an original LODO arterial identity and detection of at least two of SEMA3G/GJA4/BMX. PPARG versus fixed P3 usage was re-ranked within donor and subset; residual Spearman correlations retained the original intercept and nine covariates: log1p UMI, log1p detected genes, mitochondrial fraction, four continuous identity scores, immediate-early stress score, and cell-cycle score. Evaluation required ≥20 cells, ≥5 PPARG-detected cells, PPARG detection fraction ≥0.10, P3 LODO matching cosine ≥0.5, and a finite correlation. Summary medians weight donors equally. No new cell-level P values were calculated.

The original arterial group contained 324 cells; the stricter subset retained 159. Four donors were evaluable originally (median −0.199738; three negative and one positive). Three donors were evaluable under the stricter rule (median −0.127242; two negative and one positive), because ONFH6 retained only 15 cells. In the same three donors (ONFH1/3/5), the original median was −0.122493. The stricter subset therefore did not meet the original four-donor descriptive criterion. Full per-donor exclusions are retained in the table.

## Files and fields

- `S4_identity_markers_by_donor.tsv`: copied without numerical alteration from `donor_scope_marker_summary.tsv`.
- `S4_identity_marker_panels_by_donor.tsv`: copied without numerical alteration from `donor_scope_panel_summary.tsv`.
- `S4_identity_cell_counts.tsv`: copied without numerical alteration from `donor_scope_counts.tsv`.
- `S4_identity_marker_definitions.tsv`: copied without numerical alteration from `marker_definitions.tsv`.
- `S4_identity_PPARG_P3_by_donor.tsv`: copied without numerical alteration from `PPARG_P3_donor_sensitivity.tsv`.
- `S4_identity_PPARG_P3_summary.tsv`: copied without numerical alteration from `PPARG_P3_sensitivity_summary.tsv`.
- `S4_identity_author_endothelial_boolean.tsv`: copied without numerical alteration from `author_endothelial_boolean_crosswalk.tsv`.

Marker rows are donor × scope × gene. `cells` is the denominator, `detected_cells` the raw-count-positive count, `detection_fraction` its ratio, and `mean_log1p_cp10k` the mean including zeros. For zero-cell scopes the fraction and mean are missing. Panel rows also report any marker and at least two markers detected per cell. These counts are co-detection summaries, not new labels. Scope `all` denotes all retained main-analysis cells; `arterial_core2` is the fixed stricter subset; other scopes are original LODO heuristic labels. All identities remain operational “-like” labels in prose. Marker definitions explicitly record overlap with the original classifier.

In Figure 3A, displayed percentages average nonempty donor–identity groups equally; they are not pooled-cell detection fractions. Figure 3B reports donor-specific percentages and detected-cell counts. Full mean-expression and co-detection results are retained here even when not plotted.

The original frozen input hashes, one-to-one cell join, matrix totals, presence of all 25 requested genes, and reproduction of original v8 effects passed the checks recorded in `results/audits/historical_identity_execution_validation.json`. This is technical reproducibility evidence, not external biological validation.

## Sources

1. Liao Z, Jin Y, Chu Y, et al. Single-cell transcriptome analysis reveals aberrant stromal cells and heterogeneous endothelial cells in alcohol-induced osteonecrosis of the femoral head. Commun Biol. 2022;5:324. https://doi.org/10.1038/s42003-022-03271-6
2. Tang S, Lu H, Zheng X, et al. Single-cell RNA sequencing analysis reveals the evolution and regulatory features of specialized endothelial cell subsets in non-traumatic osteonecrosis of the femoral head. Biol Direct. 2026;21:51. https://link.springer.com/article/10.1186/s13062-026-00774-8
