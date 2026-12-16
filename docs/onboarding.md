# Onboarding

For the five people on the project. Budget about a week for the reading; start the setup on day one,
because the cluster account is the long pole.

## Day one: get the code running

```bash
git clone https://github.com/Gabriele-Bambini/Rare_Disease_Variants.git
cd Rare_Disease_Variants
git checkout claude/practical-cerf-9lfbfa     # development branch; main is the public page
python3 -m venv .venv && source .venv/bin/activate
pip install -e '.[dev]'
pytest                                         # 172 tests, about 7 seconds, no data needed
```

Every test runs on synthetic fixtures with answers computed by hand. If they pass, your environment
is fine, and you can read any module by reading its test first.

## Day one: ask for a cluster account

The Bocconi HPC cluster is where every real run happens. Accounts go to faculty and PhD students;
MSc DSBA/AI students get one through the "Introduction to Linux for HPC" course. **If you do not
have one, ask the BSML board or Bocconi's Technology Office this week** — not in February. Off
campus you also need the Bocconi VPN.

Once you have access:

```bash
bash scripts/hpc/check_cluster.sh --compute
```

It reports the partitions and accounts to put in `download_all.sbatch`, where there is space for
`DATA_DIR`, and whether each data host answers from the login node *and* from a compute node. Put
its output in the pull request; the answers differ per account and we need them written down.

## What to read, in order

1. **[plan.md](plan.md)** — where the project stands and what happens between now and June.
2. The August 2026 preprint, *Gene identity, not variant effect, dominates ClinVar benchmarks of
   missense pathogenicity predictors*
   ([DOI](https://doi.org/10.64898/2026.08.21.746180)). It is the closest published work to our
   chapter 1 and it changes what counts as a contribution. Everyone reads this one.
3. **[../results/README.md](../results/README.md)** — what we already found, including the parts
   that did not work. Read the "What this means for the design" sections; they are where the
   reasoning lives.
4. Pejaver et al. 2022 on PP3/BP4 calibration, and Bergquist et al. 2025
   ([DOI](https://doi.org/10.1016/j.gim.2025.101402)) which extends it to AlphaMissense and ESM1b.
   This is the mechanism the whole project is about.
5. Grimm et al. 2015 on circularity in predictor evaluation (the classic statement of the problem).
6. **[brainstorm.md](brainstorm.md)** §4 and §5 for the feature groups and the evaluation design.
7. Your own protocol, if you own one.

Genetics vocabulary needed: variant, missense, allele frequency, ACMG criteria, VUS, P/LP and B/LB,
review stars, deep mutational scan. About a week of reading for someone with no biology. No more
than that — the project is a measurement problem, not a biology problem.

## How we work

**Nothing is fitted before its protocol is committed.** Write the protocol, commit it, *then* run
the analysis. If you change the protocol afterwards, that is a deviation and it goes in that
protocol's Deviations log with the reason. Four protocols in `docs/` show the format. This is not
bureaucracy: it is the only reason anyone should believe our negative results.

**Tests use synthetic data with known answers.** A test that only checks the code runs is not a
test. Where an estimator is involved, plant an effect of known size and check it is recovered; see
`tests/test_promotion.py`.

**Results are reproducible or they are not results.** Primary outputs must be byte-identical across
reruns. Fix seeds, and record every download in `$DATA_DIR/MANIFEST.tsv` (the kit does this for
you). The manifest is the data snapshot record for the paper.

**Push results as CSVs, not as numbers in chat.** A run on the cluster ends with files in
`results/`, committed, with the command that produced them in the commit message.

## The repository

| Path | What |
|---|---|
| `src/rdv/clinvar.py` | streaming ClinVar TSV readers, label and review-status normalisation, the missense universe |
| `src/rdv/history.py` | per-snapshot variant states, first confident label, transitions, submitter attribution |
| `src/rdv/scores.py` | AlphaMissense, REVEL, ESM1b joins on GRCh38 coordinates, with identifier checks |
| `src/rdv/criteria.py` | ACMG/AMP evidence-code parser; which codes are decisive for a classification |
| `src/rdv/metrics.py` | within-gene weighted AUC, difference-in-differences, gene-cluster bootstrap |
| `src/rdv/clogit.py` | conditional logistic regression |
| `src/rdv/scv_text.py` | predictor mentions in submitter free text, lab-mix decomposition |
| `src/rdv/rq1.py`, `promotion.py` | the protocol 1–3 analyses |
| `src/rdv/plots.py` | figures |
| `scripts/clinvar/` | command-line drivers, one per analysis step |
| `scripts/hpc/` | resumable download kit for every dataset, SLURM-ready |
| `docs/protocol*.md` | protocols, each frozen before its analysis |
| `results/` | output tables, figures, and the written report |

Still to be written, in `src/rdv/`: `genes.py`, `splits.py`, `features/`, `models.py`,
`calibrate.py`, `ablation.py`, `dms.py`. That is the benchmark, and it is phases F1 to F4.
