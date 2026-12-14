# External conditional gene-weight specificity, v8

This follow-up protocol was defined after the v7 descriptive responses were observed. It includes **all six frozen programs**, not only P3/P5. It does not refit NMF, infer treatment efficacy, or provide a new independent disease cohort.

## Fixed inputs and definitions

Use `results/state_01/program_gene_weights.tsv` and the original v7 inputs. Require the same full feature universe for P1–P6 and exclude frozen candidate genes exactly as in v7. The primary definition is each program's top 100 positive frozen weights, with all other feature weights set to zero. The sensitivity definition uses all positive weights. Top-100 selection precedes external coverage filtering. Within each external dataset, restrict to the **observed part of the frozen NMF feature universe**, never zero-fill unmeasured genes. Report gene and weight coverage; normalize observed positive weights to sum to one. Low weight coverage (<0.6) is flagged, not silently dropped from the full comparison.

Recompute every frozen program/sample weighted response and require numerical agreement with the v7 `external_bridge_01/program_scores_by_sample.tsv` (absolute tolerance 1e-10, relative tolerance 1e-8). This is an implementation consistency check, not independent biological validation.

## Matching variables fixed without external treatment-response direction

- GSE60332: calculate each feature's mean log1p(CP10K) and count>0 detection fraction in the original ONFH `analysis_keep` cells. Average the six within-donor means/fractions with equal donor weight. Library sizes use all supplied source genes. These matching variables use no glucocorticoid response values. They match the state-discovery expression profile; they are not measured untreated expression in GSE60332.
- GSE206927: calculate mean log2(TPM+1) and TPM>0 detection fraction across the six NC samples (three NT-NC and three OxLDL-NC). Knockdown samples and KD response direction are not used for matching. NC groups contribute equally because each has three samples.
- Construct five marginal expression-mean quantile bins and three detection-fraction quantile bins, removing duplicate quantile cut points rather than splitting tied values by gene name. Cross the bins. Empty bins are omitted. Merge any nonempty bin with <20 genes into the closest other bin by Euclidean distance of the weighted centroid in normalized bin-coordinate space; choose the smallest undersized bin first, break ties by minimum original grid-bin number. Continue until all retained strata contain >=20 genes or only one stratum remains. This deterministic rule uses no program response and no treatment effect. Save every gene's original/final stratum, bin edges and merge log.

## Conditional weight-permutation null

Default 2,000 permutations, fixed seed 20261028; CLI requires at least 1,000. Within each matching stratum, permute the **full program weight vector**, including zeros. One permutation mapping is shared by all six programs and both definitions within a dataset, preserving their joint overlap/weight relationship. For GSE206927 the same mappings are also used for NT and OxLDL contrasts.

Each permutation preserves the observed feature universe, weight multiset, total weight, nonzero count and stratum membership. Save program/stratum weight sums and nonzero counts and validate preservation. The GSE60332 statistic is the equal-weight mean of eight donor-paired weighted log2(treated/untreated) responses. PPARG statistics are the differences in group-mean weighted log2(TPM+1) between KD and NC, separately for NT and OxLDL. No PPARG donor-level test is performed.

For every definition, program and contrast, report raw and background-centered effects, null mean/median/SD, null quantiles, midrank empirical percentile, and an equal-tail two-sided Monte Carlo reference p value:

`min(1, 2 * min((1 + count(null <= observed))/(B + 1), (1 + count(null >= observed))/(B + 1)))`.

Ties count in both tails, and a fixed numerical tolerance is used. The reference p value is **conditional gene-weight specificity**, not a biological-replicate p value. Background centering subtracts the corresponding sample mean over the entire externally observed frozen feature universe from both real and permuted scores. It therefore translates every statistic by the same constant: raw and centered null percentiles and p values must agree, which is explicitly checked.

BH correction is reported within each six-program contrast family. A broader BH correction spans 18 distinct program-by-contrast hypotheses (six programs × three contrasts), separately for the primary top100 and all-weight sensitivity definitions. Raw and centered statistics represent the same conditional null hypothesis and are not double-counted. BY adjustment over the same 18 hypotheses is supplied as a dependence-robust sensitivity calculation. These corrections do not change the conditional/reference interpretation.

## Separate GSE60332 donor analysis

For each program, definition and raw/centered score, enumerate all `2^8 = 256` donor sign patterns. The reference statistic is the absolute mean; the two-sided p value is the fraction of enumerated sign patterns with absolute mean at least as extreme as observed. No Monte Carlo +1 correction is added to exhaustive enumeration. This is exact enumeration **conditional on independent donors and exchangeable/symmetric paired-difference signs under the null**; it is not evidence that the original experiment randomized channel labels. Apply BH to all six programs within each definition/adjustment family, and additionally report BH across all 24 donor-test rows. Keep this table separate from the gene-weight reference tests.

## Interpretation and limitations

Weight permutation conditions on feature selection and measured expression/detection strata. It does not preserve gene-gene coexpression, so extreme responses can reflect coherent regulation as well as particular perturbation responsiveness. Gene-weight reference percentiles do not prove a unique response to alcohol, a causal state mechanism, or superior component-target prioritization. GSE60332 is hydrocortisone-treated bone endothelium; GSE206927 is PPARG perturbation in valvular endothelium with unresolved donor identities. Centered decreases are relative to the feature-universe response and must not be presented as absolute decreases. The source matrices and v7 outputs remain read-only.
