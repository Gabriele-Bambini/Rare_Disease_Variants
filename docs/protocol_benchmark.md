# Protocol 5: the gene-held-out benchmark and the circularity decomposition

**Status: draft for team sign-off, not yet frozen.** Freezing means this file is committed and
every decision below is fixed before a single model is fitted. Until the sign-off in §12 is
recorded, change it freely. After it, a change is a deviation and goes in the Deviations log with
its reason.

**Nothing in this protocol has been run.** No feature table has been built, no split drawn and no
model fitted at the time of writing.

## 0. What this measures, and what it cannot claim

Missense pathogenicity predictors are reported with accuracies above 0.9 AUROC on ClinVar. Three
things inflate that number, and they are different from each other:

1. **Gene identity.** Genes are mostly pathogenic or mostly benign in ClinVar, so a model that
   learns the gene scores well without knowing anything about the variant. Already demonstrated
   (DOI [10.64898/2026.08.21.746180](https://doi.org/10.64898/2026.08.21.746180)): a gene-prior-only
   null model reaches AUROC 0.921 under a random split. **We replicate this; we do not claim it.**
2. **Shared inputs.** Allele frequency drives the benign labels through BA1/BS1 and supports the
   pathogenic ones through PM2. A model given allele frequency is partly reading the rule that
   produced the label, not predicting biology.
3. **Label dependence on the predictors themselves.** PP3/BP4 let a predictor's output become
   evidence for the label. Protocol 4 measures how often that is decisive; here we measure what it
   does to a benchmark.

**What a result would say:** *of the AUPRC reported under a random split with all features, X
points are the gene shortcut, Y the allele-frequency channel and Z the predictor scores; what
survives against deep mutational scans is W.*

**What it would not say:** that the surviving number is a predictor's true clinical accuracy, that
the removed labels are wrong, or that any single predictor is better for a clinical laboratory.
Removing label-dependent variants also removes cases where the predictor and the truth agree, so a
drop measures *dependence*, not *bias*. Only the external anchor (§9) separates the two.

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
- **Scores:** AlphaMissense (hg38), REVEL v1.3, ESM1b LLR, as joined in `scores.parquet`.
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

The brief asks for 300 to 600 genes. The rule, applied in this order:

1. Start from the 4,308 PanelApp green genes.
2. Keep genes with a MANE Select transcript and a UniProt canonical isoform.
3. Keep genes with at least **m = 10** confident missense variants (P/LP or B/LB, review stars ≥ 1)
   in the 2026-10-12 release, **of which at least 3 in each class**.
4. If more than 600 genes remain, raise `m` by 5 and repeat step 3 until at most 600 remain. If
   fewer than 300 remain at `m = 10`, lower `m` to 8, then 6, then 5, and stop at the first value
   giving at least 300.

The both-classes minimum is not cosmetic: genes with one class contribute nothing to a within-gene
metric and make the gene-held-out folds degenerate. The ladder in step 4 means the final count is
determined by the data, not chosen after seeing results. **The realised `m` and gene count are
recorded in `results/benchmark_geneset.csv` before any model is fitted.**

Consequence to state in the write-up: this selects well-characterised genes. The benchmark is
therefore about genes a laboratory would actually test, not about the genome.

## 3. The variant set

From the universe, restricted to the gene set:

- **Positives:** aggregate classification Pathogenic or Likely pathogenic, review stars ≥ 1.
- **Negatives:** Benign or Likely benign, review stars ≥ 1.
- Excluded: VUS, conflicting, review status "no assertion criteria provided", flagged submissions.
- Required: REVEL, AlphaMissense and ESM-2 scores all present, so every model is compared on an
  identical set. Variants dropped for missing scores are counted by class and gene.

Class imbalance is reported, not corrected by resampling. Models handle it through class weights
where the library supports it; the metric (AUPRC) is the one that respects it.

## 4. Feature groups

One prefix per group, so every ablation is a column selection and no feature can be forgotten.

| Prefix | Group | Features | Circularity risk |
|---|---|---|---|
| `af_` | A. Frequency | global AF, grpmax FAF95, per-ancestry AF, nhomalt, absent-from-gnomAD flag | **high** (BA1/BS1/PM2) |
| `cons_` | B. Conservation | phyloP 241-mammal, phyloP 100-vertebrate, GERP at the position | low |
| `chem_` | C. Chemistry | Grantham, BLOSUM62, reference and alternate amino-acid class, relative position in protein | low |
| `str_` | D. Structure | contact degree and centrality in the AlphaFold 8 Å graph, relative solvent accessibility, pLDDT, distance to nearest annotated functional site | low |
| `esm_` | E. Protein language | ESM-2 650M zero-shot log-odds (mutant vs wild-type); mean-pooled embedding, 1280 dims, only in the model that uses it | none |
| `gene_` | G. Gene constraint | LOEUF, missense Z, synonymous Z, gene length | medium (gene shortcut) |
| `phen_` | F. Phenotype | mode of inheritance, number of associated HPO terms, disease count | **gene-level by construction** |
| `pred_` | P. Endorsed predictors | REVEL, AlphaMissense | **high**, comparator and ablation only |
| `hot_` | H. Hotspot probe | count of known pathogenic variants within 8 Å, excluding the variant itself | **leakage by construction** |

Group F is gene-level, like G: it cannot distinguish two variants in the same gene. It is kept
separate from G because the brief asks for phenotype features and because the two transfer
differently across held-out genes. Group H is never in a reported model; it exists to make leakage
visible (§8, prediction 4).

Features are computed from data dated no later than the ClinVar snapshot. Group H is computed
**within the training fold only** — counting pathogenic neighbours from the test fold would be
direct label leakage, which is the thing we are measuring, not a thing we do.

## 5. Splits

Five folds in every scheme, seed 20261216, assignment recorded to `results/splits/`.

| Scheme | Unit held out | Purpose |
|---|---|---|
| `random` | variant | the inflated reference; not a result |
| `gene` | gene | **primary** |
| `family` | connected component of a gene-similarity graph | the honest upper bound on transfer |
| `temporal` | labels first confident after 2024-01-01 | the deployment-like setting |

The family graph: MMseqs2 all-against-all over the canonical protein sequences of the gene set, edge
at ≥30% identity with ≥50% coverage, connected components. If MMseqs2 is unavailable on the
cluster, fall back to HGNC gene groups and say which was used. Folds are stratified on gene class
balance and size, so no fold is all-benign.

For `temporal`, the split date is fixed at 2024-01-01 regardless of what it does to fold sizes.

## 6. Metrics

Primary **AUPRC**, as the brief asks and as the imbalance demands. Reported with:

- AUROC, for comparison with the published literature.
- **Per-gene macro AUROC** over held-out genes with both classes, reusing `rdv.metrics` (the
  within-gene weighted AUC and gene-cluster bootstrap already written and tested for protocols 1–3).
- **Calibration:** Brier score, a reliability diagram, and expected calibration error in 10 bins.
  Models are calibrated by isotonic regression fitted inside the training folds only. Stated
  explicitly: calibrated to ClinVar's class ratio, not to any clinical prior.
- **Confidence intervals: cluster bootstrap over genes** (2,000 replicates) for every number,
  including the differences in §8. Never a bootstrap over variants.

## 7. Models

| Model | Role |
|---|---|
| Logistic regression, L2, standardised inputs | the interpretable baseline the brief asks for |
| XGBoost | the reference, with SHAP for attribution |
| Gene prior only | sanity baseline: pathogenic fraction of the gene, from the training folds |
| AF only, Grantham only | sanity baselines |
| Labels shuffled within gene | the floor; anything above it in a gene-held-out split is suspicious |
| REVEL, AlphaMissense, ESM-2 zero-shot, as single scores | the published predictors, on identical splits |

Hyperparameters are tuned by nested cross-validation **inside the training folds**, with a fixed
grid written into the code before the first run. Every configuration tried is counted and the count
is reported, so the final number can be read with the number of attempts behind it.

EBM (explainable boosting) and the integer scorecard from brainstorm §4.2 are optional extensions
for F5, not part of this protocol.

## 8. The decomposition: the headline

All quantities are AUPRC differences on the same variant set, with gene-cluster bootstrap
intervals. The waterfall runs from the number a paper would report to the honest one:

| Step | Estimand | What it isolates |
|---|---|---|
| start | `AUPRC(random, all features)` | the reported-style number |
| D1 | `− AUPRC(gene, all features)` | the gene shortcut |
| D2 | `− AUPRC(family, all features)` | homology beyond the gene |
| D3 | `AUPRC(family, all) − AUPRC(family, all minus pred_)` | the endorsed predictor scores |
| D4 | `… minus af_` | the allele-frequency channel |
| D5 | `… minus gene_ and phen_` | gene-level priors |
| end | `AUPRC(family, cons_ + chem_ + str_ + esm_)` | the honest number |

Ablations are cumulative in that order, and each is also reported singly (leave-one-group-out), so
the reader can see how much of each drop is shared between groups.

**Four predictions, stated now:**

1. D1 is the largest single term.
2. D3 is larger for REVEL-containing models than for AlphaMissense-containing ones, by the
   asymmetry in §0.
3. D4 is larger on the full set than on the rare-only stratum (brainstorm H2): restricted to
   variants with AF < 1e-4 in every ancestry group, the frequency channel has little left to say.
4. Adding group H raises AUPRC under `random` and not under `gene`. This is the leakage probe: if
   it fails, the splits are not doing what we think they are, and §10's gate applies.

## 9. External validation

The only labels in this project not written by humans reading predictors.

- ProteinGym DMS assays overlapping the gene set; MAVEdb for genes ProteinGym lacks. Assay coverage
  (how many genes, how many variants) is reported before any correlation is.
- **Spearman correlation per assay**, between each model's score and the assay value, with the
  direction of the assay normalised so that higher means more damaging. Macro-averaged over assays,
  with a bootstrap over assays.
- The comparison that matters: does the honest model (§8, end) lose less against DMS than it loses
  against ClinVar? A model that collapses on ClinVar but holds on DMS was reading circularity, not
  biology.
- **ProteinGym's clinical benchmark is not used as external truth.** Its labels come from ClinVar.
  This is the brief's own warning and it is correct.

## 10. Decision rules, fixed now

- **Gate.** If prediction 4 of §8 fails — group H does not inflate under `random`, or it does
  inflate under `gene` — the splits are wrong and §8's numbers are not interpreted until it is
  fixed. This is a check on our own code, and it must pass before anything is reported.
- **Headline claim.** The decomposition is reported whatever its values; there is no null to
  accept or reject. A term counts as **material** if its bootstrap interval excludes zero and its
  point estimate is at least 0.01 AUPRC; otherwise it is reported as not distinguishable from zero.
- **H4 (what survives).** The honest model "comes close to" AlphaMissense if their macro Spearman
  against DMS differ by less than 0.05 with an interval including zero. Otherwise the gap is
  reported as it is. No tuning after seeing this number.
- **Replication language.** D1 and the gene-prior baseline are described as replicating the August
  2026 preprint, with its figures quoted alongside ours, whichever way ours come out.

## 11. Threats

- **The gene set is not the genome.** §2 selects well-studied genes with both classes. Transfer to
  a newly characterised gene is not measured by this design.
- **Ancestry.** gnomAD frequencies are ancestry-specific; a variant rare in Europeans and common
  elsewhere looks pathogenic to a model given only a global figure. Per-group AF and grpmax are in
  group A for this reason, and an error analysis on ancestry-differential variants is reported.
- **DMS coverage is small and biased** toward genes someone chose to assay, usually cancer and
  developmental genes with strong prior interest.
- **Review stars ≥ 1 is a weak filter.** Only 3.3% of confident labels had two or more stars when
  first confident (`results/README.md` §1), so a 2-star sensitivity analysis will be underpowered;
  it is reported with that caveat rather than omitted.
- **AlphaMissense's training data overlaps group A.** It uses population frequency. Its D4 is
  therefore not interpretable as "AlphaMissense is independent of frequency".
- **Hyperparameter search inflates.** Counted and reported; the honest number is the one from the
  configuration fixed before the final run.
- **One snapshot.** A different ClinVar release changes every count.

## 12. Outputs and sign-off

Outputs: `results/benchmark_geneset.csv`, `results/benchmark_main.csv`,
`results/benchmark_waterfall.csv`, `results/benchmark_dms.csv`, `results/splits/`, figures from
`scripts/benchmark/`, and a section in `results/README.md`.

**Sign-off.** Freezing requires the owners of work packages 2 and 3 to have read this file and
recorded their agreement in the pull request, and the realised gene set (§2) to be committed. Date
and names go here when that happens.

## Deviations log

None: not yet frozen.
