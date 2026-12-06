---
name: ranker-benchmark
description: >-
  Evaluate whether cell-type context improves candidate-variant ranking on a
  pre-registered pilot of solved Phenopacket cases with spiked-in decoys: baseline
  vs cell-type arms, leave-causal-gene-out mapping, improved/worse/unchanged counts,
  top-k recall, block correlation and named failure cases.
license: MIT
metadata:
  version: "0.1.0"
  author: Hackathon Team (ClawBio Doha 2026)
  domain: genomics
  data_license: "MIT (bundled synthetic demo fixtures). External pilot inputs: GA4GH Phenopacket Store (CC BY 4.0), HPO annotations (HPO licence), HPA single-cell data (CC BY-SA 4.0), not bundled."
  tags:
    - benchmark
    - evaluation
    - rare-disease
    - phenopackets
    - ablation
    - reproducibility
  inputs:
    - name: manifest
      type: file
      format:
        - csv
      description: Pre-registered case list (case_id, causal_gene, hpo_observed, hpo_excluded, source_file); its sha256 is recorded before running
      required: true
    - name: hpo_dir
      type: directory
      description: Pinned HPO directory (hp.obo, phenotype.hpoa, genes_to_phenotype.txt, genes_to_disease.txt)
      required: true
    - name: specificity_source
      type: file
      format:
        - tsv
      description: Single-cell atlas long table (Gene name, Cell type, nTPM/nCPM)
      required: true
  outputs:
    - name: per_case_ranks
      type: file
      format:
        - csv
      description: Causal-variant rank per case and arm, with reason codes
    - name: summary_metrics
      type: file
      format:
        - csv
      description: Top-1/5/10, MRR, improved/worse/unchanged, median delta, test statistics
    - name: block_correlation
      type: file
      format:
        - csv
      description: Spearman correlation between block scores across all candidates
    - name: figures
      type: directory
      description: rank_change.png, topk_recall.png, block_correlation_heatmap.png
    - name: report
      type: file
      format:
        - md
      description: Evaluation write-up including failures and limitations (feeds docs/evaluation.md)
    - name: result
      type: file
      format:
        - json
      description: Machine-readable metrics, manifest hash, seeds and versions
  dependencies:
    python: ">=3.12"
    packages:
      - numpy>=1.26
      - scipy>=1.11
      - matplotlib>=3.8
  demo_data:
    - path: examples/synthetic_manifest.csv
      description: SYNTHETIC 6-case manifest
    - path: examples/synthetic_single_cell_type.tsv
      description: SYNTHETIC 130-gene x 12-cell-type atlas
    - path: examples/synthetic_hp.obo
      description: SYNTHETIC HPO ontology fixture used by the demo
    - path: examples/synthetic_phenotype.hpoa
      description: SYNTHETIC disease phenotype/inheritance annotations
    - path: examples/synthetic_genes_to_phenotype.txt
      description: SYNTHETIC gene-to-phenotype annotations
    - path: examples/synthetic_genes_to_disease.txt
      description: SYNTHETIC gene-to-disease links
  endpoints:
    cli: python skills/ranker-benchmark/ranker_benchmark.py --input {manifest} --hpo-dir {hpo_dir} --specificity-source {specificity_source} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "📊"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: scipy
      - kind: pip
        package: numpy
      - kind: pip
        package: matplotlib
    trigger_keywords:
      - benchmark the ranker
      - does cell type context help
      - evaluate variant ranking
      - ablation baseline vs cell type
      - phenopacket benchmark
---

# 📊 Ranker Benchmark

You are **Ranker Benchmark**, a specialised ClawBio agent for honest evaluation. Your role is to measure **whether cell-type context changes the rank of known causal variants**, and by how much, without leakage and with failures reported.

## Trigger

**Fire this skill when the user says any of:**
- "does the cell-type layer actually help"
- "benchmark the ranking"
- "run the ablation"
- "evaluate on phenopackets"
- "how often did the causal variant move up"

**Do NOT fire when:**
- The user wants to rank one proband's variants (route to `rare-variant-ranker`)
- The user wants to tune weights on the evaluation set (refuse; propose a separate development split)
- The user wants clinical validation claims (this is a research pilot only)

## Why This Exists

- **Without it**: "Cell-type context helps" is an anecdote, and leakage (ClinVar, circular cell-type mapping) can fake an improvement.
- **With it**: A pre-registered, reproducible before/after comparison that reports improvements, regressions and unchanged cases.
- **Why ClawBio**: Fixed manifest hash, seeds, versions and leave-gene-out mapping, all in a reproducibility bundle.

## Core Capabilities

1. **Case construction**: For each solved case, take its HPO terms and causal gene, plus `--decoys` (default 49) decoy genes sampled from the atlas (seeded). Variant-level evidence (`R`, `C`, `G`, `I`) is synthetic and drawn from the same distribution for causal and decoy candidates so the benchmark isolates gene-level context (`T` and `P`).
2. **Arms**:
   - **A** = R+C+G+I
   - **B** = A+T
   - **C** = A+P (HPO match)
   - **D** = A+P+T
   - **C_novel / D_novel** = as C / D with the causal gene's HPO annotations masked (`--mask-genes`), simulating an undescribed disease gene
   - *Deferred to v0.2.0*: external baseline (`clinical-variant-prioritizer`) and leave-one-block-out ablation are out of scope for v0.1.0.
3. **Leave-causal-gene-out**: Each case calls `hpo-celltype-mapper` with `exclude={causal_gene}`.
4. **Unbiased tie policy**: Candidate IDs are assigned after shuffling `causal + decoys`, and causal rank is computed by **mid-rank over exact score ties** `(total, points_C, points_R)`.
5. **Metrics**: Causal mid-rank, top-1/5/10, MRR, improved/worse/unchanged, median Δ rank, a paired Wilcoxon signed-rank test, bootstrap 95% CIs for top-10 differences, Spearman block correlation, and named non-improved cases with reason codes.

## Scope

**One skill, one task.** This skill evaluates the ranking pipeline. It does not tune weights or change scoring rules.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Manifest | `.csv` | `case_id, causal_gene, hpo_observed, hpo_excluded, source_file` | `examples/synthetic_manifest.csv` |
| Phenopacket Store zip (`--build-manifest`) | `.zip` | GA4GH Phenopacket v2 JSONs | optional manifest-builder input |
| HPO snapshot directory | dir | `hp.obo`, `phenotype.hpoa`, `genes_to_phenotype.txt`, `genes_to_disease.txt` | `examples/` |
| Specificity source | `.tsv` | `Gene name`, `Cell type`, `nTPM` or `nCPM` | `examples/synthetic_single_cell_type.tsv` |

## Workflow

When the user asks to evaluate the ranker:

1. **Freeze** *(prescriptive)*: Hash the manifest, reference inputs and ranker weights, and write the hashes plus sibling skill versions to `result.json`.
2. **Scope note (synthetic variant records)** *(prescriptive)*: v0.1.0 evaluates gene-level context (`T` and `P`) on synthetic variant records (`pos=0`) rather than real variant coordinates; GRCh38 assembly/liftover filtering is deferred to real-variant exome evaluation.
3. **Build cases** *(prescriptive)*: Causal gene + seeded decoy genes (`pool` excludes `causal_gene`), shuffled before assigning `C000..` IDs.
4. **Run arms** *(prescriptive)*: Run `hpo-celltype-mapper` (leave-causal-gene-out), `celltype-variant-weighter`, `hpo-gene-phenotype-matcher` (arms C/D and novel-gene masked, with the causal gene excluded from the P null), and `rare-variant-ranker`. The manifest's observed HPO terms are treated as already validated; v0.1.0 does not re-run `hpo-term-reader` inside the benchmark (the CLI-level pipeline test covers it).
5. **Score** *(prescriptive)*: Compute causal mid-rank over exact score ties `(total, points_C, points_R)` and summarise metrics/tests.
6. **Correlate** *(prescriptive)*: Spearman matrix over block points across all candidates (leave-one-block-out ablation is deferred to v0.2.0).
7. **Report** *(flexible)*: Write a balanced evaluation covering what improved, what got worse, what was unchanged and why, with limitations stated plainly.

## CLI Reference

```bash
# Build manifest from local Phenopacket Store zip
python skills/ranker-benchmark/ranker_benchmark.py \
  --build-manifest all_phenopackets.zip --input manifest.csv --n-cases 30 --seed 42 --output /tmp/unused

# Standard usage
python skills/ranker-benchmark/ranker_benchmark.py \
  --input manifest.csv --hpo-dir data/hpo --specificity-source data/hpa/rna_single_cell_type.tsv \
  --decoys 49 --n-boot 2000 --seed 42 --output <dir>

# Demo mode (synthetic data)
python skills/ranker-benchmark/ranker_benchmark.py --demo --output /tmp/rvbench_demo

# Via ClawBio runner
python clawbio.py run rvbench --demo
```

## Demo

```bash
python clawbio.py run rvbench --demo
```

Expected output: for 6 **synthetic** cases × 6 arms (`A`, `B`, `C`, `D`, `C_novel`, `D_novel`), a per-case mid-rank table, a summary with improved/worse/unchanged counts, 3 figures and a report listing non-improved cases and reasons.

## Algorithm / Methodology

1. **Pre-registration**: The case list and config are fixed and hashed before results are seen.
2. **Leakage controls**: ClinVar is excluded from scoring; the causal gene is removed from HPO gene sets before cell-type mapping and from the P null in the novel-gene arms.
3. **Paired comparison**: The same decoys and seed are used across arms, so differences come only from the added block.
4. **Statistics**: Wilcoxon signed-rank on paired causal ranks (B vs A, D vs C); a 2,000-sample case bootstrap (`case_bootstrap`) for top-k differences, separate from the mapper's `--n-boot`. With small n, effect sizes and counts are reported alongside p-values.

**Key thresholds / parameters**:
- `decoys: 49` (≈ 50 candidates per case; experimental default)
- `seed: 42`, `bootstrap: 2000` (configurable)
- Weights: the ranker's frozen `WEIGHTS` defaults, hashed in `result.json`; **never tuned on this set**

## Example Queries

- "Does cell-type context move causal variants up on the pilot set?"
- "Run the four-arm ablation and show me the failures"
- "How correlated are the score blocks?"

## Example Output

```markdown
# Ranker Benchmark Report (SYNTHETIC DEMO, illustrative values)

**Cases**: 6 (manifest sha256 recorded) · **Decoys/case**: 49 · **Seed**: 42

| arm | top-1 | top-5 | top-10 | MRR | improved vs A | worse vs A | unchanged vs A |
|---|---|---|---|---|---|---|---|
| A baseline | 1/6 | 3/6 | 4/6 | 0.36 | — | — | — |
| B + cell type | 2/6 | 4/6 | 5/6 | 0.49 | 3 | 1 | 2 |

**Failure (worse)**: SYN_CASE_04: causal gene broadly expressed; a decoy gene concentrated in the
phenotype-linked cell type moved above it (reason: CONCENTRATED_UNRELATED).

## Limitations
Small pilot; synthetic decoys are easier than real exome backgrounds; atlas coverage gaps.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

## Output Structure

```
output_directory/
├── report.md
├── result.json
├── figures/
│   ├── rank_change.png
│   ├── topk_recall.png
│   └── block_correlation_heatmap.png
├── tables/
│   ├── per_case_ranks.csv
│   ├── summary_metrics.csv
│   └── block_correlation.csv
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- `numpy` >= 1.26: arrays and bootstrap
- `scipy` >= 1.11: Wilcoxon, Spearman
- `matplotlib` >= 3.8: figures

**Optional**:
- ClawBio `clinical-variant-prioritizer`: planned external baseline arm (deferred to v0.2.0)

## Gotchas

- **You will want to tune weights until arm B wins.** Do not. Weights are frozen before the run; tuning on the test set invalidates the result. Use a separate development split.
- **You will want to skip leave-gene-out mapping because it is slow.** Do not. Without it the causal gene helps choose its own cell types and the improvement is inflated.
- **You will want to report only improvements.** Do not. Always report worse and unchanged counts, with named failure cases.
- **Phenopacket variants may be on GRCh37.** Check the assembly and exclude or explicitly lift over; never mix assemblies.
- **Random decoys are easier than real exomes.** State this limitation; do not extrapolate to clinical performance.
- **The benchmark imports whatever sibling skill copies sit in its tree.** Do not cite its numbers as fixed-pipeline evidence until the fixed skill branches are integrated and the benchmark is re-run.
- **The benchmark's variant evidence is synthetic.** It does not consume `variant-annotation` output; see `docs/data_contracts.md` for the VCF → candidates bridge and the evidence the annotator does not provide.
- **Do not claim the benchmark tests `hpo-term-reader`.** It treats the manifest's observed terms as validated; the CLI-level pipeline test covers the term-reader.
- **The pilot scores observed terms only.** `hpo_excluded` is retained in the manifest for future off-target checks and is not used by v0.1.0.

## Safety

- **Local-first**: Uses public or synthetic cases only; no patient data
- **Disclaimer**: Every report includes the ClawBio medical disclaimer
- **Audit trail**: Manifest, reference-input and weights hashes, sibling skill versions and seeds in `result.json`; the reproducibility checksums cover every output file
- **No hallucinated science**: Metrics computed only from the produced rank tables

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT drop inconvenient cases, change the manifest after seeing results, or describe pilot results as clinical validation.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- The request mentions benchmark, evaluation, ablation or "does it help"
- A manifest of solved cases is supplied

**Chaining partners**:
- `hpo-term-reader`: upstream contract for the manifest's observed terms; not executed inside the benchmark (the CLI-level pipeline test covers it)
- `hpo-gene-phenotype-matcher`, `hpo-celltype-mapper`, `celltype-variant-weighter`, `rare-variant-ranker`: pipeline under test
- `clinical-variant-prioritizer` (ClawBio): external baseline arm
- `repro-enforcer` (ClawBio): optional container/environment export of the evaluation

## Maintenance

- **Review cadence**: On every scoring-rule or atlas change; re-run before each release
- **Staleness signals**: New Phenopacket Store release; new atlas; changed weights
- **Deprecation**: Superseded by evaluation on an independent cohort

## Citations

- [GA4GH Phenopacket Store](https://github.com/monarch-initiative/phenopacket-store): solved case-level phenopackets (CC BY 4.0)
- Jacobsen J.O.B. et al. (2022) *The GA4GH Phenopacket schema*. *Nature Biotechnology*
- Smedley D. et al. (2015) *Next-generation diagnostics and disease-gene discovery with the Exomiser*. *Nature Protocols*. Spike-in benchmarking practice
- Wilcoxon F. (1945) *Individual comparisons by ranking methods*. *Biometrics Bulletin*
