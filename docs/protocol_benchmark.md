# Protocol 5: the gene-held-out benchmark and the circularity decomposition

**Status: draft 2, revised after review, for team sign-off. Not yet frozen.** Freezing means this file
is committed and every decision below is fixed before a single model is fitted. Until the sign-off in
§12 is recorded, change it freely. After it, a change is a deviation and goes in the Deviations log
with its reason. What changed between draft 1 and draft 2 is listed in the revision history at the end.

**Nothing in this protocol has been run.** No feature table has been built, no split drawn and no
model fitted at the time of writing.

## 0. What this measures, and what it cannot claim

Missense pathogenicity predictors are reported with accuracies above 0.9 AUROC on ClinVar. Three
things inflate that number, and they are different from each other:

1. **Gene identity.** Genes are mostly pathogenic or mostly benign in ClinVar, so a model that
   learns the gene scores well without knowing anything about the variant. Already demonstrated
   (DOI [10.64898/2026.08.21.746180](https://doi.org/10.64898/2026.08.21.746180)): a gene-prior-only
   null model reaches AUROC 0.921 under a random split. **We compare with this; we do not claim it**
   (§10 says when the word "replicates" may be used).
2. **Shared inputs.** Allele frequency drives the benign labels through BA1/BS1 and supports the
   pathogenic ones through PM2. A model given allele frequency is partly reading the rule that
   produced the label, not predicting biology.
3. **Label dependence on the predictors themselves.** PP3/BP4 let a predictor's output become
   evidence for the label. This is measured on **two separate axes, never added**:
   - the **feature side** (§8.1): how much a model leans on predictor scores, by removing them from
     its inputs;
   - the **label side** (§8.2): what happens to the same models when the labels that rest on PP3/BP4
     are removed from the evaluation, using protocol 4's definitions, on the subset of variants whose
     evidence is documented (a few percent of the universe).

**What a result would say:** *of the AUPRC reported under a random split with all features, so many
points are the gene shortcut and so many the homology beyond the gene; the credit for the rest is
shared among allele frequency, REVEL, AlphaMissense, gene-level priors and the biological groups,
with the range each could have under another removal order; on the documented subset, removing the
PP3/BP4-dependent labels changes the models by L; and what the models keep, read against deep
mutational scans on the same scale (AUROC, and AUPRC at the benchmark's prevalence), is W.*

**What it would not say:** that the surviving number is a predictor's true clinical accuracy, that
the removed labels are wrong, or that any single predictor is better for a clinical laboratory.
Removing label-dependent variants also removes cases where the predictor and the truth agree, so a
drop measures *dependence*, not *bias*. Only the external anchor (§9) separates the two. The residual
model of §8.1 is still scored on ClinVar labels, and conservation and chemistry feed the predictors
that PP3/BP4 cite, so it is a residual after three channels, **not** "the honest number".

### An asymmetry to keep in view

The three predictors we compare stand in different relations to the labels, and this predicts the
shape of the ablation before we run it:

| Predictor | Trained on | Expected exposure |
|---|---|---|
| REVEL | supervised, on variant sets overlapping ClinVar | variant-level circularity, direct |
| AlphaMissense | population frequency and structure, no clinical labels | shares the allele-frequency channel |
| ESM-2 zero-shot | protein sequence only | none of the three |

Stating this in advance is what makes the pattern interpretable rather than a post-hoc story. If
the ordering of the drops does not follow this table, that is a finding and it gets reported as one.

## 1. Data

All from the snapshot already downloaded and recorded in `$DATA_DIR/MANIFEST.tsv`.

- **Labels:** ClinVar release 2026-10-12, `variant_summary`. Missense universe as built by
  `rdv.clinvar.missense_universe` (GRCh38 single-nucleotide variants whose HGVS protein change is
  one amino-acid substitution; start-loss and stop changes excluded): 2,552,260 variants.
- **Gene set:** PanelApp green genes (433 public panels, 4,308 unique genes), with mode of
  inheritance.
- **Scores:** AlphaMissense (hg38), REVEL v1.3, ESM1b LLR, as joined in `scores.parquet`; ESM-2 is
  computed for the selected genes only (§4, group E).
- **Frequency:** gnomAD v4.1 joint slices at MANE Select coding positions.
- **Conservation:** phyloP 241-mammal and 100-vertebrate bigWigs.
- **Structure:** AlphaFold DB models; UniProt feature annotations.
- **Phenotype:** HPO `genes_to_phenotype`, `phenotype.hpoa`.
- **Constraint:** gnomAD v4.1 constraint metrics (LOEUF, missense Z).
- **External truth:** ProteinGym DMS substitutions; MAVEdb where ProteinGym lacks an assay.

Identifier hygiene throughout: MANE Select transcript against UniProt canonical isoform, reference
amino acid checked, dropped variants logged and counted. `rdv.scores` already does this and reports
its mismatches (1,073 wild-type mismatches on ESM1b, left unscored).

## 2. The gene set

The brief asks for 300 to 600 genes. The rule, applied in this order (`rdv.genes.select`):

1. Start from the 4,308 PanelApp green genes.
2. Keep genes with a MANE Select transcript and a UniProt canonical isoform.
3. Count each gene's **confident missense variants**: P/LP or B/LB, review stars ≥ 1, with REVEL,
   AlphaMissense and ESM1b all present. Keep genes with at least **m = 10**. **There is no condition
   on how the variants split between the two classes.**
4. If more than 600 genes remain, raise `m` by 5 (15, 20, 25, … up to 100) and repeat until at most
   600 remain. If fewer than 300 remain at `m = 10`, lower `m` to 8, then 6, then 5, and stop at the
   first value giving at least 300.
5. If no rung lands in [300, 600], **the run stops** (`Selection.require_in_range`). The program has
   no discretion: the choice is written in the pull request by the owners of work packages 1 and 2,
   with the counts, before anything is fitted.
6. ESM-2 is computed after the selection. Variants it cannot score are dropped from the benchmark
   set and counted by gene and class. The gene set is **not** redrawn.

**Why there is no minimum per class.** The first draft required at least 3 variants of each class.
That conditions the selection on the quantity the gene-shortcut term measures: at ten variants it
confines every gene's pathogenic fraction to 0.3 to 0.7, and the band widens only as `m` rises. In a
simulation with invented parameters (U-shaped gene fractions, lognormal gene sizes), the same pool and
the same `m` gave a gene-prior-only AUROC lower by 0.03 to 0.09 with the floor than without it.
The size of the effect on real data is unknown; its direction is not. The reasons given for the floor
do not hold: single-class genes are already skipped by the within-gene metrics, and fold balance is
guaranteed by the greedy placement and checked by `fold_report`.

**Reported before any model is fitted** (`results/benchmark_geneset.csv` and `selection_summary`): the
realised `m`, the gene and variant counts, the share of single-class genes, the 10th, 50th and 90th
percentile of the per-gene pathogenic fraction, and the share of variants in the five largest genes.
Also reported: the gene-prior-only AUROC under a random split, on (a) the selected set and (b) every
PanelApp green gene with at least `m` confident variants, so the effect of selection on D1 is visible
and the comparison with the preprint is made on the pool that is closest to its own.

Consequences to state in the write-up: the ladder keeps the genes with the most ClinVar evidence, so
the benchmark is about genes a laboratory would actually test, not about the genome; and a handful of
large genes can hold a large share of the variants, which §3 and §6 handle.

## 3. The variant set

From the universe, restricted to the gene set:

- **Positives:** aggregate classification Pathogenic or Likely pathogenic, review stars ≥ 1.
- **Negatives:** Benign or Likely benign, review stars ≥ 1.
- Excluded: VUS, conflicting, review status "no assertion criteria provided", flagged submissions.
- Required: REVEL, AlphaMissense and ESM-2 scores all present, so every model is compared on an
  identical set. Variants dropped for missing scores are counted by class and gene.

Class imbalance is reported, not corrected by resampling. Models handle it through class weights
where the library supports it; the metric (AUPRC) is the one that respects it.

**Large genes.** The primary metrics are unweighted over variants. Two sensitivity analyses are fixed
now, in the spirit of the lab-quarter cap of protocols 1 to 3: each variant weighted by
`min(1, 200 / n_gene)`, and the set without its five largest genes. A statement in the headline is made
only if it keeps its sign and its materiality (§10) under both; otherwise it is reported as driven by
large genes.

## 4. Feature groups

One prefix per group, so every ablation is a column selection and no feature can be forgotten.

| Prefix | Group | Features | Circularity risk |
|---|---|---|---|
| `af_` | A. Frequency | global AF, grpmax FAF95, per-ancestry AF, nhomalt, absent-from-gnomAD flag | **high** (BA1/BS1/PM2) |
| `cons_` | B. Conservation | phyloP 241-mammal, phyloP 100-vertebrate, GERP at the position | low, but feeds the predictors PP3/BP4 cite |
| `chem_` | C. Chemistry | Grantham, BLOSUM62, reference and alternate amino-acid class, relative position in protein | low, same remark |
| `str_` | D. Structure | contact degree and centrality in the AlphaFold 8 Å graph, relative solvent accessibility, pLDDT, distance to nearest annotated functional site | low |
| `esm_` | E. Protein language | ESM-2 zero-shot score, one number (below) | none from the inputs |
| `emb_` | E2. Embedding | ESM-2 variant-position embedding difference, 1280 dims (below) | none from the inputs, **but a supervised model on it is not label-naive** |
| `gene_` | G. Gene constraint | LOEUF, missense Z, synonymous Z, gene length | medium (gene shortcut) |
| `phen_` | F. Phenotype | mode of inheritance, number of associated HPO terms, disease count | **gene-level by construction** |
| `predrev_` | P1. REVEL | REVEL | **high**, comparator and ablation only |
| `predam_` | P2. AlphaMissense | AlphaMissense | **high**, comparator and ablation only |
| `hot_` | H. Hotspot probe | count of known pathogenic variants within 8 Å, excluding the variant itself | **leakage by construction** |

REVEL and AlphaMissense are separate groups because the asymmetry of §0 is a statement about each of
them, and prediction 2 of §8.3 could not be tested if they sat in one group.

**ESM-2 (work package 4 owns this block).**
- Checkpoint `esm2_t33_650M_UR50D`.
- `esm_` is the **masked-marginal** log-odds (Meier et al. 2021): mask the variant position and take
  log p(alternate) − log p(reference) at that position, sign normalised so that higher means more
  damaging.
- **Long proteins.** ESM-2 was trained on crops of about 1,024 tokens and its behaviour on longer
  inputs is not validated; many of the genes the ladder keeps are long (BRCA2 has 3,418 residues, MYH7
  1,935, SCN5A 2,016, CFTR 1,480). Every variant is scored from **one window of 1,022 residues centred
  on the variant**, clipped at the termini. This rule is fixed here.
- Cost. Masked-marginal needs one forward pass per position. Work package 4 times one gene end to end
  (plan, work package 4). If the budget does not allow it, the fallback is the wild-type-marginal score
  from windows of 1,022 with stride 511, and **the switch is made before the freeze and written here**,
  never after the first result.
- `emb_` is the difference between the final-layer hidden state of the mutant and of the reference
  sequence at the variant position (same window). **Mean-pooled sequence embeddings are not used
  anywhere:** they are constant within a gene, so they are a barcode of the gene, and a tree model on
  them would memorise genes under a random split and learn nothing under a held-out one. `emb_` appears
  only in the separate robustness row of §7, never in the waterfall.

Group F is gene-level, like G: it cannot distinguish two variants in the same gene. It is kept
separate from G because the brief asks for phenotype features and because the two transfer
differently across held-out genes. Group H exists to make leakage visible (§10) and is never in a
reported model.

Features are computed from data dated no later than the ClinVar snapshot. **Group H is computed
out of fold.** For a training row it counts pathogenic neighbours among the variants of the *other
inner folds*, the inner split being of the same kind as the outer one; for a test row it counts them
among all training variants. Counting from the whole training fold for training rows and from the
training fold for test rows would give the two sets different distributions under a grouped split
(training rows with positive counts, test rows always zero), and the probe would then fall under
`gene` whatever the splits did. Under `gene` and `family` the inner split is grouped, so the feature is
zero for every row: it is silent there by construction, and informative only through the negative
controls of §10.

## 5. Splits

Seed 20261216 for the primary partition of every scheme, assignment recorded to `results/splits/`.

| Scheme | Unit held out | Purpose |
|---|---|---|
| `random` | variant | the inflated reference; not a result. Five folds |
| `gene` | gene | **primary.** Five folds |
| `family` | connected component of a gene-similarity graph | the upper bound on transfer. Five folds |
| `temporal` | snapshot | a deployment-like check. **One** train/test cut, not five folds. First test snapshot **2024-04**, which is `first_snapshot_after("2024-01-01")` |
| `contaminated` | gene, with 10% of variants moved to another fold (`rdv.splits.contaminate`, seed 20261217) | the negative control of §10. Never a result |

**The temporal cut.** An entry first confident at snapshot S was labelled during the quarter before S
(protocol 1, window boundary), so the 2024-01 snapshot holds labels from the end of 2023. A cut at
"2024-01-01" taken as a string against snapshot labels puts 2024-01 in training; the same cut written
as `2024-01` puts it in test. `temporal_split` therefore accepts only snapshot labels and refuses
anything else. The scheme has no waterfall term and no prediction: it reports the AUROC and
AUPRC at prevalence π\* (§6) of the final models and the baselines, as the setting in which the gene
prior is allowed to work.

**Partitions.** The primary partition is deterministic (jitter 0): its seed breaks ties between
equal-sized genes and nothing else, so the large genes never move. To measure how much a result
depends on how genes were dealt into folds, the waterfall models (§8.1) are also run on **20 further
partitions** per scheme (`random`, `gene`, `family`), seeds 20261300 to 20261319, jitter 0.3. The mean
and standard deviation of every estimand across them are reported, and the standard deviation enters
the intervals through `rdv.decomposition.combined_interval`.

**The family graph.** MMseqs2 all-against-all over the canonical protein sequences of the gene set,
edge at ≥30% identity with ≥50% coverage, connected components. Connected components chain: one large
family joins unrelated genes through intermediates. The share of variants in the largest component
(`largest_group_share`) must be at most 1/5; if it is above, the identity threshold is raised to 40%,
then 50%, and the first value that satisfies it is used and recorded in `results/splits/`. If 50% does
not satisfy it, or MMseqs2 is unavailable on the cluster, HGNC gene groups are used and the write-up
says so.

**Fold balance.** Grouped schemes use the greedy balance of `rdv.splits` (positives first, then size),
not a stratification on class mix. `fold_report` must show both classes in every fold before anything
is fitted.

## 6. Metrics

**The number is the AUPRC of pooled out-of-fold predictions at the native prevalence of the benchmark
variant set.** Every waterfall term compares models on that same set, so the prevalence is common.
AUPRC has the prevalence as its baseline, so two scorers with the same discrimination score differently
on sets with different class mixes (AUROC 0.90 is AUPRC 0.68 at 15% positives and 0.98 at 85%).
**Whenever sets or strata with different prevalence are compared** (the rare-only stratum, the DMS
overlap against ClinVar, the label-side subsets, the temporal cut) native AUPRC is not compared. The
comparison is made in AUROC and in `rdv.prc.average_precision_at_prevalence` at **π\* = the prevalence
of the full benchmark variant set**.

Reported with:

- AUROC, for comparison with the published literature.
- **Per-gene macro AUROC** over held-out genes with both classes, reusing `rdv.metrics`.
- Per-fold values (minimum and maximum) beside every pooled number, so heterogeneity between folds is
  visible.
- **Calibration:** Brier score, a reliability diagram, and expected calibration error in 10 bins.
  Models are calibrated by isotonic regression fitted on the **inner out-of-fold predictions** of the
  training folds (an inner split of the same kind as the outer one), then applied to the held-out fold,
  so that fold models are on a common scale before their predictions are pooled. Stated explicitly:
  calibrated to ClinVar's class ratio, not to any clinical prior.
- **Intervals:** gene-cluster bootstrap (2,000 replicates) over the pooled predictions of the primary
  partition, which captures the sampling of the test genes and not the refitting of the models, **plus**
  the standard deviation across the 20 further partitions, combined by `combined_interval`. Never a
  bootstrap over variants.

## 7. Models

| Model | Role |
|---|---|
| XGBoost | the reference and the **primary model of the waterfall**, with SHAP for attribution |
| Logistic regression, L2, standardised inputs | the interpretable twin the brief asks for. Its waterfall is reported in full beside XGBoost's |
| Gene prior only | sanity baseline: pathogenic fraction of the gene in the training folds. Under `gene` and `family` the gene is unseen, the score is constant and the AUPRC equals the prevalence, which is the check; its informative value is under `random`, the setting of the preprint |
| AF only, Grantham only | sanity baselines |
| Labels shuffled within gene | the floor for variant-level signal (it keeps each gene's pathogenic fraction, so it is not a floor for the gene prior) |
| REVEL, AlphaMissense, ESM-2 zero-shot, as single scores | the published predictors, on identical splits |
| XGBoost with `emb_` | robustness row only, never in a waterfall |

**One model carries each headline statement.** XGBoost does, and a statement of the headline is made
only if it also holds for logistic regression; otherwise it is reported as model-dependent and given
per model.

**Tuning.** Hyperparameters are tuned by nested cross-validation inside the training folds, **with
inner folds of the same kind as the outer ones** (grouped by gene for `gene`, by component for
`family`, stratified at random for `random`). Ungrouped inner folds would reward configurations that
memorise genes and then fail on held-out ones. The grid is written into the code before the first run.
Every configuration tried is counted and the count is reported.

EBM (explainable boosting) and the integer scorecard from brainstorm §4.2 are optional extensions for
F5, not part of this protocol.

## 8. The decomposition: the headline

### 8.1 Feature side

**Players.** Eight groups: `af_`, `cons_`, `chem_`, `str_`, `esm_`, gene-level (`gene_` and `phen_`
together), `predrev_`, `predam_`.

**Shapley table.** On the `family` split, primary partition, the pooled AUPRC of every one of the 2⁸ =
256 subsets of players, for XGBoost and for logistic regression (the empty subset is a constant model
predicting the training prevalence). `rdv.decomposition.shapley` gives each group's credit averaged
over every removal order, and `marginal_range` the smallest and largest contribution it can have in any
context. **The Shapley value is what is quoted for a group.** The reason is overlap: AlphaMissense is
trained on population frequency and REVEL embeds conservation, so whichever of those groups is removed
first looks small, and a cumulative term is an order and not a fact.

**The waterfall** is the narrative, from the number a paper would report to the residual. All
quantities are AUPRC differences on the same variant set, with intervals from §6:

| Step | Estimand | What it isolates |
|---|---|---|
| start | `AUPRC(random, all features)` | the reported-style number |
| D1 | `− AUPRC(gene, all features)` | the gene shortcut |
| D2 | `− AUPRC(family, all features)` | homology beyond the gene |
| D3 | `AUPRC(family, all) − AUPRC(family, all minus predrev_ and predam_)` | the endorsed predictor scores |
| D3rev, D3am | the same, removing only `predrev_` or only `predam_` | each predictor alone |
| D4 | `… minus af_` | the allele-frequency channel, after D3 |
| D5 | `… minus gene_ and phen_` | gene-level priors, after D3 and D4 |
| residual | `AUPRC(family, cons_ + chem_ + str_ + esm_)` | what is left after three channels, still scored on ClinVar |

Every cumulative term is quoted with the `marginal_range` of its group and with its Shapley value.
`all features` means every group of §4 except `emb_` and `hot_`.

### 8.2 Label side

This axis uses protocol 4's sets **exactly as it defines them** (`docs/protocol_criteria.md` §6): **U**
(variants with a consistent listing submission of their class), **A** (the computational code, PP3 or
BP4, is decisive) and the null of random removal that keeps each (gene, class) cell's count. Nothing
is parsed again.

Models: the out-of-fold predictions on `family` of all features, all features minus the predictor
groups, and the residual model; and the single scores REVEL, AlphaMissense and ESM-2. For each model t
and the removed set A: `Δ_t(A) = metric_t(U \ A) − metric_t(U)` and `D_t(A) = Δ_t(A) − mean of the null
Δ` (1,000 draws, seed 20261218), in **AUROC and AUPRC at π\*** (removal changes the class mix, so
native AUPRC is not used). Two primary tests, **Holm** over the two (`rdv.rq1.holm`): REVEL and the
all-features model. The rest is descriptive.

**Coverage is stated first:** |U| over the benchmark set and |A| over U. Protocol 4 reports that 89% of
pathogenic and 93% of benign submissions list no codes, so U is expected to be a few percent of the
variants. Every label-side statement is made for U and for nothing else, and `D_t(A)` is never added to
a feature-side term.

### 8.3 Predictions, stated now

1. For XGBoost, **D1 is the largest of D1 to D5**, and the same holds for logistic regression, or it is
   reported as model-dependent.
2. **D3rev is larger than D3am**, by the asymmetry of §0. The difference is reported with its combined
   interval.
3. **D4 is smaller on the rare-only stratum than on the full set**, where the stratum is variants with
   AF < 1e-4 in every ancestry group, compared in AUROC and in AUPRC at π\*. This prediction is
   **partly mechanical**: restricting the range of a feature removes most of what it can say. It is
   reported together with the shape of the `af_` effect (SHAP dependence) as a description of brainstorm
   H2, not as a test of a causal channel.
4. The leakage controls of §10 behave as described there.
5. On the documented subset, the label-side drop is ordered REVEL ≥ AlphaMissense ≥ ESM-2 zero-shot.

## 9. External validation

The only labels in this project not written by humans reading predictors.

- ProteinGym DMS assays overlapping the gene set; MAVEdb for genes ProteinGym lacks. **Assay coverage
  (how many genes, how many variants, how many assays pass the criteria below) is reported before any
  correlation is.**
- **Binary call.** ProteinGym's binary column where it exists; for MAVEdb the assay's own classification
  where it provides one. An assay with neither is used for Spearman only. Direction is normalised so
  that higher means more damaging.
- **Out-of-fold predictions only.** Every DMS variant is scored by the model of the fold in which its
  gene was held out, so no model scores a gene it was trained on. Features are computed for variants
  that ClinVar does not label exactly as for the others.
- **A common scale.** The ClinVar number and the DMS number must be in the same unit to be subtracted.
  On the set **M** of variants that have both a ClinVar label (in the benchmark set) and a DMS binary
  call, each model's AUROC and AUPRC at π\* are computed **against ClinVar and against DMS, on the same
  variants**. The difference is what changes when only the label source changes. On all DMS variants,
  AUROC and AUPRC at π\* against the DMS call. Per assay with at least 10 variants in each class, then
  the macro average over assays with a bootstrap over assays. Spearman per assay is secondary.
- The comparison that matters: does the residual model (§8.1) lose less against DMS than it loses
  against ClinVar? A model that collapses on ClinVar but holds on DMS was reading circularity, not
  biology. The reverse is a finding too: ClinVar pathogenicity needs a clinical consequence that a
  molecular assay does not measure.
- **ProteinGym's clinical benchmark is not used as external truth.** Its labels come from ClinVar.
  This is the brief's own warning and it is correct.

## 10. The gate and the decision rules, fixed now

**Gate.** Nothing in §8 is interpreted until G1 and G2 pass; G3 is described below.

- **G1, exact.** `assert_disjoint` on every `gene` partition (by gene) and every `family` partition (by
  gene and by component), and `fold_report` with both classes in every fold. Exact and cheap, so it is
  the real check that the genes are separated.
- **G2, a probe that can fail.** The hotspot feature `hot_` (§4, out of fold) is added to one model
  class on three splits: `random`, `contaminated`, `gene`. It must **raise** the AUPRC under `random`
  and under `contaminated` (the lower bound of the combined interval of the difference above zero), and
  leave it unchanged under `gene`. The earlier wording ("it raises under `random` and does not raise
  under `gene`") was true for any model, including one whose splits were broken, because the probe was
  constant in test and could only fall. A probe that does not rise on the deliberately broken split
  cannot see a leak, and the splits are not trusted until it does.
- **G3, homology.** The probe `fam_` is the pathogenic fraction of the most similar training gene at ≥
  30% identity (0 if none). It must rise under `gene` (homologs sit in training), rise under a
  contaminated `family` split, and be constant under `family`. If fewer than 10% of the genes have a
  homolog above the threshold, the probe is uninformative: D2 is then expected to be small and is
  reported with that note. G3 failing on its contaminated arm blocks D2 only.

**Materiality.** A decomposition term is **material** if its combined 95% interval (§6) excludes zero
and its point estimate is at least 0.01 AUPRC (`rdv.decomposition.is_material`). Next to every term is
**what the design could have detected**, 2.8 times its standard error (`detectable`): a term below it is
reported as *below detectability*, which is not the same as zero. A term that is material but whose
Holm-adjusted p-value (`rdv.rq1.holm` over D1 to D5 within a model class, two-sided normal p from the
point estimate and the combined standard error) exceeds 0.05 is called **suggestive**. The 0.01 is a
judgement, not derived from data. Before the freeze, the gene-bootstrap standard error of the AUPRC
difference between REVEL and AlphaMissense on the realised set is computed (no model is fitted) and
committed with the gene set; if its `detectable` value exceeds 0.01, that is stated, since protocols 1
to 3 showed that the noise of this kind of design can exceed what a point estimate suggests.

**H4 (what survives).** The residual model "comes close to" AlphaMissense if the 95% interval of the
difference in macro AUROC against DMS lies **inside ±0.05** (`rdv.decomposition.equivalent`). "Not
significantly different" is not closeness: with few assays the interval is wide and always contains
zero. At least **15 assays** must pass the criteria of §9; with fewer, H4 is not evaluated and only the
coverage is reported. Otherwise the gap is reported as it is. No tuning after seeing this number.

**Headline claim.** The decomposition is reported whatever its values; there is no null to accept or
reject, only terms that are or are not distinguishable from zero.

**Replication language.** D1 and the gene-prior baseline are reported **next to the preprint's
figures**, on both the selected set and the unfiltered pool of §2, whichever way they come out. The word
"replicates" is used only if the pool's gene-prior AUROC is within 0.03 of 0.921 (a judgement, not
derived) and the predictors beat the null with the same sign; the difference between the two sets is
reported as the effect of the selection.

## 11. Threats

- **The gene set is not the genome.** §2 selects well-studied genes. Transfer to a newly characterised
  gene is not measured by this design. The ladder favours large genes, which also tend to be long and
  heavily submitted.
- **Ancestry.** gnomAD frequencies are ancestry-specific; a variant rare in Europeans and common
  elsewhere looks pathogenic to a model given only a global figure. Per-group AF and grpmax are in
  group A for this reason, and an error analysis on ancestry-differential variants is reported.
- **DMS coverage is small and biased** toward genes someone chose to assay, usually cancer and
  developmental genes with strong prior interest. DMS also measures molecular function, not clinical
  pathogenicity.
- **Review stars ≥ 1 is a weak filter.** Only 3.3% of confident labels had two or more stars when
  first confident (`results/README.md` §1), so a 2-star sensitivity analysis will be underpowered;
  it is reported with that caveat rather than omitted.
- **The label side covers a few percent of the variants.** What it finds holds for variants whose
  evidence is documented, which are not a random sample.
- **Type-2 circularity is not removed by the split.** REVEL and AlphaMissense were trained on genes
  that overlap ours, so a held-out gene can still be familiar to the feature. Only the ablation of
  `predrev_` and `predam_` addresses it.
- **AlphaMissense's training data overlaps group A.** It uses population frequency. Its D4 is
  therefore not interpretable as "AlphaMissense is independent of frequency".
- **ESM-2 beyond its context.** The window rule of §4 is a convention, not a validation.
- **Family components chain.** Handled by the size rule of §5, at the price of a weaker separation when
  the threshold is raised.
- **Hyperparameter search inflates.** Counted and reported; the number reported is the one from the
  configuration fixed before the final run.
- **One snapshot.** A different ClinVar release changes every count.

## 12. Outputs and sign-off

Outputs: `results/benchmark_geneset.csv`, `results/benchmark_main.csv`,
`results/benchmark_waterfall.csv`, `results/benchmark_shapley.csv`, `results/benchmark_labelside.csv`,
`results/benchmark_gate.csv`, `results/benchmark_partitions.csv`, `results/benchmark_dms.csv`,
`results/splits/`, figures from `scripts/benchmark/`, and a section in `results/README.md`.

**Sign-off.** Freezing requires the realised gene set (§2) to be committed and **each owner to have
recorded agreement, in the pull request, on the sections they own**:

| Work package | Sections |
|---|---|
| 1. Data and cluster | §1, §2 |
| 2. Splits and evaluation | §5, §6, §10 |
| 3. Features and models | §4 (except group E), §7, §8.1 |
| 4. ESM-2 | §4 group E and E2, the ESM-2 part of §9 |
| 5. Circularity audit and writing | §8.2 |

Date and names go here when that happens.

## Revision history

- **2026-12-16, draft 1.** First draft.
- **2026-12-18, draft 2, after review.** Changed:
  - §2: no minimum per class; the ladder is the one the text states (steps of 5, matching the code);
    a miss stops the run; `selection_summary` and the unfiltered-pool gene prior are reported.
  - §0, §8.1, §9: the cascade ends in a residual, not "the honest number", and the DMS comparison is on
    the same scale (AUROC, AUPRC at π\*) as the ClinVar one.
  - §0, §8.2: the label side is a separate axis, built on protocol 4's sets, with its coverage stated.
  - §4, §10: the hotspot probe is computed out of fold and is checked against a deliberately broken
    split; a homology probe is added for the family split.
  - §4, §8.1, §8.3: REVEL and AlphaMissense are separate groups; group credit is a Shapley value with
    the range over removal orders; prediction 2 is now testable.
  - §4: ESM-2 scoring rule and window fixed; mean-pooled embeddings removed.
  - §5: the temporal scheme is one cut at snapshot 2024-04; 20 jittered partitions measure the
    dependence on how genes are dealt into folds; a size rule for the family graph.
  - §6, §8.3: AUPRC is compared across strata only at a fixed prevalence.
  - §7: one primary model per headline; nested folds and isotonic calibration are grouped.
  - §10: equivalence instead of non-significance for H4, with a minimum number of assays; materiality
    reported with detectability and Holm; replication language tied to the pool.
  - §12: all five owners sign the sections they own.

## Deviations log

None: not yet frozen.
