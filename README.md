# Rare Disease Variants — Pathogenicity Predictor Benchmark

> **Status:** Ongoing research project at **Bocconi Students for Machine Learning (BSML)** (started October 2026; target output June 2027), led by Gabriele Bambini with a five-member research team.

## Research Question

How much of the reported performance of missense-variant pathogenicity predictors on **ClinVar** rare-disease genes is inflated by **label circularity** when evaluated under standard random splits rather than strict **gene-held-out splits**?

## Overview

- **Dataset:** ClinVar missense variants across rare-disease genes.
- **Evaluation design:** Head-to-head comparison of pathogenicity predictors under standard random splits vs. strict gene-held-out splits to isolate circularity leakage.
- **Repository status:** Code, split definitions, and evaluation scripts are under active development and will be released upon project completion.
