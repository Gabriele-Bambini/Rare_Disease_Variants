# Plan: December 2026 to June 2027

*Supersedes the timetable in [brainstorm.md](brainstorm.md) §7. The research framing of that
document still stands; what changes is which question is the headline, and the order of work.*

## 0. Where the project stands, honestly

Two things are true at once.

**The infrastructure is real.** A ClinVar label history over 40 quarterly snapshots (2.55M
missense variants), validated joins to AlphaMissense, REVEL and ESM1b, within-gene weighted AUC
with gene-cluster bootstrap, conditional logit, an ACMG criteria parser, a resumable HPC download
kit for every dataset, and 172 offline tests with hand-computed answers. Four protocols were
frozen before the analyses they govern were run, and the deviations were logged. This is a better
foundation than most student projects reach at any point.

**None of the assignment has been done.** The BSML brief for project 15 asks for five things:
a 300–600 gene set, gene-held-out splits fixed before fitting, logistic regression and XGBoost with
SHAP over frequency/conservation/phenotype features, a leakage ablation, and ESM-2 embeddings
compared against AlphaMissense. Weeks 1 to 5 went instead into an original question — do predictors
shape the labels they are graded on? — which returned a bounded null (protocol 1), an inconclusive
result (protocol 2) and an unconfirmed lead (protocol 3). Protocol 4, which measures explicit
PP3/BP4 use, was frozen on 2026-10-27 and **has never been run**.

The RQ1 work is not wasted: it produced the label history, the scores and the metrics that the
benchmark needs, and it is a publishable negative result in its own right. But it cannot be the
project's output, because the project was commissioned as a benchmark.

## 1. What the headline is now

> **Under gene-held-out evaluation on rare-disease genes, how much of the reported accuracy of
> missense pathogenicity predictors survives, and how much of what is left depends on labels the
> predictors helped write?**

Three chapters, in order of weight:

1. **The benchmark** (the assignment). Gene-held-out splits, interpretable models, the circularity
   ablation ladder, ESM-2 against AlphaMissense on identical splits.
2. **The label-dependence audit** (protocol 4, already frozen). How many ClinVar labels turn on
   PP3/BP4, and what a benchmark looks like with those labels removed. This is the mechanism behind
   chapter 1's ablation, measured directly rather than inferred.
3. **The feedback-loop tests** (protocols 1–3, done). A bounded negative result, reported as such,
   with the reasons the design may have been blind.

### Two findings that constrain the design

**Gene-held-out alone is no longer a contribution.** The August 2026 preprint *Gene identity, not
variant effect, dominates ClinVar benchmarks of missense pathogenicity predictors*
(DOI [10.64898/2026.08.21.746180](https://doi.org/10.64898/2026.08.21.746180)) reports that a null
model scoring each variant by its gene's pathogenic fraction reaches AUROC 0.921 under a random
split, that four predictors beat it by only 0.036–0.044, and that the ranking changes within gene
(AlphaMissense third to first), checked against 47 DMS assays. **Read it in week one.** Our H3 is a
replication; say so. Originality has to come from chapters 1's ablation *decomposition* and from
chapter 2, which that work does not cover.

**ESM1b is no longer an untouched control.** ClinGen calibrated AlphaMissense, ESM1b and VARITY for
PP3/BP4 use (Bergquist et al., *Genet Med* 2025,
DOI [10.1016/j.gim.2025.101402](https://doi.org/10.1016/j.gim.2025.101402)). Protocols 1 and 2 use
ESM1b as the *non-endorsed* control, in windows running to 2026-10. If labs adopted it after the
2024 preprint, the control moves with the treated predictor and the difference-in-differences
attenuates toward zero. This does not overturn the null — the estimates are near zero with a noise
floor above them — but it is a limitation that belongs in the record, and ESM-2 (not ESM1b) should
carry the "never saw clinical labels" role in chapter 1.

An outside magnitude to compare our ablation against: recalibrated thresholds reclassify a median
5% of missense VUS (Dubé et al., *Genet Med Open* 2026,
DOI [10.1016/j.gimo.2026.104395](https://doi.org/10.1016/j.gimo.2026.104395)).

## 2. How the work runs

Execution is on the **Bocconi HPC cluster**, by the team. This repository supplies code, offline
tests and runbooks; the cluster supplies data, CPU and GPU.

The division is deliberate and should be kept:

| Here | On the cluster |
|---|---|
| Library code in `src/rdv/`, one module per concern | Every run that touches real data |
| Tests on synthetic fixtures with hand-computed answers | `scripts/hpc/download_all.sh`, then `scripts/benchmark/*.py` |
| Protocols frozen before the analysis they govern | Results pushed back as CSVs plus `MANIFEST.tsv` |

**Nothing is fitted before its protocol is committed.** This is the project's one methodological
commitment and the reason its negative results are worth reading. A protocol changed after the
freeze is a deviation and goes in that protocol's Deviations log.

## 3. Phases

Dates allow for the January and May/June exam sessions, when load drops.

| Phase | Window | Goal | Done when |
|---|---|---|---|
| **F0** | 16 Dec – 10 Jan | One branch holds everything. Team onboarded. HPC accounts confirmed for all five. | `check_cluster.sh --compute` has been run by someone with an account and its output is in the repo |
| **F1** | 12 Jan – 6 Feb | Data complete on the cluster. Gene set fixed. **Benchmark protocol frozen.** | `docs/protocol_benchmark.md` committed before any model is fitted; `MANIFEST.tsv` covers every stage |
| **F2** | 9 Feb – 6 Mar | Features A–D and G. Baselines. Random vs gene-held-out vs family-held-out. | The gap between random and gene-held-out AUPRC is measured and plotted |
| **F3** | 9 Mar – 3 Apr | Logistic regression, XGBoost, SHAP. The circularity waterfall. In parallel: protocol 4 executed. | Waterfall figure exists; `results/criteria_*.csv` written |
| **F4** | 6 Apr – 1 May | ESM-2 zero-shot and embeddings on GPU. External DMS evaluation. Calibration. | ESM-2 and AlphaMissense compared on identical splits, scored against DMS |
| **F5** | 4 May – 29 May | Robustness, strata, package release with the published splits. | `pip install` gives a working `rdv` with the splits and evaluation functions |
| **F6** | 1 Jun – 20 Jun | Report, presentation, preprint. | Submitted |

**Cut order if time runs short:** the loop simulation (brainstorm §3.4), the family-held-out split,
the structure features (group D), the integer scorecard. Keep the ablation ladder and the DMS
check: without them there is no result, only a leaderboard.

## 4. Work packages

Five people, one owner each. Code review weekly, swapped.

| # | Owner of | First task |
|---|---|---|
| 1 | **Data and cluster.** Download kit, manifests, reproducibility. | Finish the three untested stages (`conservation`, `alphafold`, `esm`) and record what they produce |
| 2 | **Splits and evaluation.** The protocol, metrics, bootstrap, published splits. | Draft `docs/protocol_benchmark.md`; define the family-held-out graph |
| 3 | **Features and models.** Groups A–D, G; logistic regression, XGBoost, SHAP. | Gene set selection rule; the AF features from the gnomAD slices |
| 4 | **ESM-2.** Zero-shot log-odds and embeddings, GPU jobs. | Confirm GPU partition and queue limits; time one gene end to end |
| 5 | **Circularity audit and writing.** Protocol 4 execution, the paper. | `scripts/clinvar/criteria_audit.py`, following the frozen protocol exactly |

## 5. Design decisions already taken

- **Gene set.** 300–600 PanelApp green genes, selected by a rule written down before it is applied
  (the kit already downloads 4,308 green genes from 433 panels). The rule needs a minimum count of
  confident missense variants per gene, or the gene-held-out folds are degenerate.
- **Phenotype features are gene-level.** HPO terms and inheritance mode attach to the gene, not the
  variant. Under a gene-held-out split they are not leakage in the usual sense, but they are gene
  identity in a thin disguise, and they transfer only as far as the gene similarity does. They get
  their own feature group and their own ablation row, never mixed into "biology".
- **ESM-2, not ESM1b, is the label-naive predictor** in chapter 1, for the reason in §1.
- **The honest benchmark is checked against DMS**, not against a held-out slice of ClinVar. The
  brief says this plainly and it is right: ProteinGym's clinical benchmark takes its labels from
  ClinVar and is not external.
- **`main` stays a short public page** until the benchmark is finished. Development happens on a
  branch; the detailed map lives in `docs/`.

## 6. Risks

| Risk | What we do about it |
|---|---|
| No truly independent test set | DMS/MAVEdb only as the external anchor, with its coverage stated |
| Overlap with the August 2026 preprint | Gene-held-out declared as replication; the contribution is the decomposition and chapter 2 |
| Degenerate folds (genes with one class only) | Minimum-count rule in the gene set; within-gene metrics skip single-class genes already |
| Ancestry-specific allele frequency | Per-group AF and `grpmax`; a dedicated error analysis on ancestry-differential variants |
| GPU queue or quota blocks ESM-2 | Zero-shot log-odds first (cheap, one pass), embeddings second; the comparison survives without embeddings |
| Exam sessions | F1 and F5 are sized small on purpose |
| Protocol 4 never gets run | It is work package 5's first task, in parallel with F3, not after it |
