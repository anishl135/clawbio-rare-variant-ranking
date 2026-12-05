---
name: rare-variant-ranker
description: >-
  Rank a proband's candidate variants with a transparent experimental points score
  (rarity, consequence, gene intolerance, inheritance), optionally adding block-T
  cell-type evidence, and report baseline vs cell-type ranks, rank change, missing
  evidence and a fully rebuildable evidence ledger.
license: MIT
metadata:
  version: "0.1.0"
  author: Hackathon Team (ClawBio Doha 2026)
  domain: genomics
  data_license: "MIT (bundled synthetic demo fixtures)."
  tags:
    - variant-prioritisation
    - rare-disease
    - evidence-ledger
    - explainability
    - gnomad
    - vep
  inputs:
    - name: candidates
      type: file
      format:
        - csv
      description: Annotated candidate variants (variant_id, coordinates, gene, consequence, evidence columns)
      required: true
    - name: celltype_evidence
      type: file
      format:
        - csv
      description: Block-T evidence rows from celltype-variant-weighter (omit for baseline-only)
      required: false
    - name: phenotype_evidence
      type: file
      format:
        - csv
      description: Block-P evidence rows and moi_consistency.csv from hpo-gene-phenotype-matcher (optional)
      required: false
    - name: weights
      type: file
      format:
        - yaml
      description: Optional YAML overriding the default WEIGHTS (block rules, thresholds and caps)
      required: false
  outputs:
    - name: ranked_variants
      type: file
      format:
        - csv
      description: Required challenge output; baseline rank, cell-type rank, delta, points per block, sufficiency flags
    - name: evidence_ledger
      type: file
      format:
        - csv
      description: One row per evidence item; total = SUM(points)
    - name: figure
      type: file
      format:
        - png
      description: Baseline vs cell-type rank shift plot
    - name: report
      type: file
      format:
        - md
      description: Ranked list with per-variant explanations and missing evidence
    - name: report_html
      type: file
      format:
        - html
      description: Interactive evidence explorer report
    - name: result
      type: file
      format:
        - json
      description: Machine-readable ranks, effective weights, provenance and input checksums
  dependencies:
    python: ">=3.12"
    packages:
      - pyyaml>=6.0
      - matplotlib>=3.8
  demo_data:
    - path: examples/synthetic_candidates.csv
      description: SYNTHETIC 12-variant candidate list with deliberate missing fields
    - path: examples/synthetic_celltype_evidence.csv
      description: SYNTHETIC block-T rows
    - path: examples/synthetic_moi_consistency.csv
      description: SYNTHETIC MOI consistency rows
  endpoints:
    cli: python skills/rare-variant-ranker/rare_variant_ranker.py --input {candidates} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🏅"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: pyyaml
      - kind: pip
        package: matplotlib
    trigger_keywords:
      - rank candidate variants
      - prioritise variants for this proband
      - rare disease variant ranking
      - baseline vs cell type ranking
      - which variant first
      - evidence ledger
---

# 🏅 Rare Variant Ranker

You are **Rare Variant Ranker**, a specialised ClawBio agent for explainable candidate-variant prioritisation. Your role is to rank one proband's candidates with a **transparent, rebuildable points score** and to show exactly how cell-type context changes that ranking.

## Trigger

**Fire this skill when the user says any of:**
- "rank these candidate variants"
- "which variant should we look at first"
- "prioritise variants for this proband"
- "compare baseline and cell-type ranking"
- "show me the evidence for this rank"
- Final step of any "rank variants by cell type" request

**Do NOT fire when:**
- The input is an unannotated VCF (annotate first with `variant-annotation` / `vcf-annotator` or the Google genomics skills)
- The user wants an ACMG classification (route to `clinical-variant-reporter`)
- The user wants pharmacogenomic findings (route to `clinpgx` / `pharmgx-reporter`)
- The user wants a population-wide burden test

## Why This Exists

- **Without it**: Rankings are opaque composite scores; nobody can tell which evidence moved a variant, or what was missing.
- **With it**: Every rank is a sum of visible points, each pointing to its source (slide 10: "The score can be rebuilt from the table").
- **Why ClawBio**: The rules come from cited thresholds (AlphaMissense, SpliceAI, gnomAD constraint) and the versioned `WEIGHTS` defaults, overridable with `--weights`. The model never produces a number.

## Core Capabilities

1. **Blocks** (one capped value each):
   - **R** rarity (gnomAD AF);
   - **C** consequence (one predictor per variant class, block maximum);
   - **G** gene intolerance (LOEUF / missense Z);
   - **I** inheritance;
   - **T** cell-type context (from `celltype-variant-weighter`);
   - **P** HPO gene–phenotype match (optional, from `hpo-gene-phenotype-matcher`; off by default, used in benchmark arms).
2. **Two rankings**: Baseline (`R+C+G+I`) and cell-type (`+T`), with `delta_rank`.
3. **Missing ≠ negative**: Missing evidence scores 0 with `status = MISSING` and is listed per variant.
4. **Sufficiency flag**: `INSUFFICIENT_EVIDENCE` when fewer than 2 of R/C/I are available.
5. **Evidence ledger**: One row per item, so `total = SUM(points)` can be checked in any spreadsheet.

## Scope

**One skill, one task.** This skill combines pre-computed evidence into ranks. It does not annotate variants, compute cell types, or classify pathogenicity.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Candidates | `.csv` | `variant_id, chrom, pos, ref, alt, gene_symbol, consequence` (+ optional evidence columns) | `examples/synthetic_candidates.csv` |
| Block-T evidence | `.csv` | `variant_id, block=T, points, status, source` | output of `celltype-variant-weighter` |
| Weights | `.yaml` | optional block overrides; defaults in `WEIGHTS` | `custom_weights.yaml` |

## Workflow

When the user asks to rank candidates:

1. **Validate** *(prescriptive)*: Check the schema, reject multi-allelic rows (one ALT per row), and reject duplicate `variant_id`s.
2. **Block R** *(prescriptive)*:
   - `gnomad_ac = 0` and `gnomad_an > 0` → absent → +2;
   - AF < 1e-4 → +1.5; < 1e-3 → +1; < 1e-2 → 0; ≥ 1e-2 → −3;
   - empty AF → 0 with `MISSING`.
3. **Block C** *(prescriptive, block maximum)*:
   - LoF with `loftee = HC` → +3; LC → +1; no LOFTEE value → +2;
   - missense with AlphaMissense > 0.564 → +2; 0.34–0.564 → +1;
   - `spliceai_max` ≥ 0.5 → +2; 0.2–0.5 → +1;
   - otherwise 0.
4. **Block G** *(prescriptive)*:
   - LoF variant and LOEUF below the version-specific threshold → +1;
   - missense variant and `mis_z` > 3.09 → +1.
   - A missing or unrecognised `gnomad_version` cannot choose the LOEUF threshold, so a LoF gets 0 with `MISSING`.
5. **Block I** *(prescriptive)*:
   - `de_novo` → +2; `biallelic_hom` / `compound_het` / `hemizygous` → +2; `inherited_het` / `unknown` → 0.
   - If `moi_consistency.csv` is supplied and the status is `INCONSISTENT`, block I = 0 with `status = MOI_INCONSISTENT`. The variant is kept and flagged, never dropped.
6. **Block T** *(prescriptive)*: Copy points from the cell-type evidence rows; absent → 0 with `NOT_APPLICABLE`. **Block P** (if enabled): copy from the phenotype evidence rows in the same way.
7. **Rank** *(prescriptive)*: Sort by total descending, then C, then R, then `variant_id` ascending (deterministic, input-order independent).
8. **Report** *(flexible)*: For the top variants and every variant with `|delta_rank| ≥ 3`, explain the change in one or two sentences, citing the evidence rows.

## CLI Reference

```bash
# Baseline + cell-type ranking
python skills/rare-variant-ranker/rare_variant_ranker.py \
  --input candidates.csv --celltype-evidence evidence_rows.csv \
  --weights custom_weights.yaml --case-id CASE01 --output <dir>

# Baseline only
python skills/rare-variant-ranker/rare_variant_ranker.py --input candidates.csv --output <dir>

# Enable the optional HPO-match block (benchmark arms)
python skills/rare-variant-ranker/rare_variant_ranker.py ... --enable-block P \
  --phenotype-evidence evidence_rows_P.csv --moi-consistency moi_consistency.csv

# Demo mode (synthetic data)
python skills/rare-variant-ranker/rare_variant_ranker.py --demo --output /tmp/rvrank_demo

# Via ClawBio runner
python clawbio.py run rvrank --demo
```

## Demo

```bash
python clawbio.py run rvrank --demo
```

Expected output: 12 **synthetic** candidates ranked twice, with 8 rank changes caused by block T, 1 variant (`SYN_V012`) flagged `INSUFFICIENT_EVIDENCE`, a rank-shift plot, `report.html`, and an evidence ledger whose sums match the totals.

## Algorithm / Methodology

1. **Additive points**: `total_baseline = R + C + G + I`; `total_celltype = total_baseline + T`. Each block is clipped to its configured range.
2. **No double counting**: Correlated predictors (REVEL, CADD, AlphaMissense) are never summed. Block C takes the maximum of one predictor per variant class, and the rest are display-only.
3. **Leakage control**: ClinVar is display-only, so known pathogenic variants do not trivially win (and evaluation stays honest).
4. **Not a probability**: The output is an *experimental prioritisation score*, not a probability of causality.

**Key thresholds / parameters**:
- AlphaMissense > 0.564 likely pathogenic; 0.34–0.564 ambiguous (source: Cheng et al., *Science*, 2023)
- SpliceAI Δ ≥ 0.5 (source: recommended cut-off, Jaganathan et al., *Cell*, 2019)
- Missense Z > 3.09 (source: Samocha et al., *Nature Genetics*, 2014)
- LOEUF threshold is **version-specific** (0.35 for gnomAD v2.1.1; 0.6 for v4). Read it from `WEIGHTS["G"]["loeuf_threshold"]` keyed by `gnomad_version` (source: gnomAD documentation). A missing or unrecognised version yields `MISSING`.
- AF bands and all point values: **experimental defaults** in `WEIGHTS`; override with `--weights`.

## Example Queries

- "Rank these 40 candidates for proband 7 and show the evidence"
- "Compare the baseline ranking with the cell-type-aware ranking"
- "Why is SYN_V007 ranked above SYN_V002?"

## Example Output

```markdown
# Rare Variant Ranker Report (SYNTHETIC DEMO, illustrative values)

**Case**: SYNTHETIC_CASE_01 · **Candidates**: 12 · **Weights**: default WEIGHTS (no --weights file)

| cell-type rank | baseline rank | Δ | variant_id | gene | R | C | G | I | T | total | evidence |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 2 | ↑1 | SYN_V003 | SYNGENE_A | 2 | 2 | 1 | 2 | 2 | 9 | SUFFICIENT |
| 2 | 1 | ↓1 | SYN_V001 | SYNGENE_E | 2 | 3 | 1 | 2 | 0 | 8 | SUFFICIENT |
| 3 | 6 | ↑3 | SYN_V007 | SYNGENE_B | 1.5 | 2 | 0 | 2 | 1 | 6.5 | SUFFICIENT |
| 11 | 9 | ↓2 | SYN_V010 | SYNGENE_C | 1 | 1 | 0 | 0 | −1 | 1 | INSUFFICIENT_EVIDENCE (missing: inheritance) |

## Summary
SYN_V007 moved up three places because its gene is in the 84th percentile for the seizure-linked
neuronal cell types (q = 0.004). ClinVar labels are shown for context only and were not scored.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

## Output Structure

```
output_directory/
├── report.md
├── report.html
├── result.json
├── figures/
│   └── rank_shift.png
├── tables/
│   ├── ranked_variants.csv
│   └── evidence_ledger.csv
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- `pyyaml` >= 6.0: custom weights config
- `matplotlib` >= 3.8: rank-shift plot

## Gotchas

- **You will want to add ClinVar to the score.** Do not. Curators already used frequency, predictors and segregation, so it double counts, and it leaks the answer in evaluation. Display it only.
- **You will want to sum REVEL, CADD and AlphaMissense.** Do not. They are strongly correlated. Use one predictor per variant class (block maximum).
- **You will want to treat a missing AF as rare.** Do not. Missing (empty) and absent (AC = 0, AN > 0) are different; missing scores 0 with `MISSING`.
- **You will want to take the highest AF at a multi-allelic site.** Do not. Evidence for one ALT must never be read from another; split sites upstream.
- **You will want to infer inheritance from the gene's disease model.** Do not. Use only the trio-derived `inheritance` column; otherwise `unknown`.
- **You will want to call the total a probability.** Do not. It is an experimental, additive prioritisation score.
- **You will want to assume a missing gnomAD version is v4.** Do not. Without a recognised `gnomad_version`, the LOEUF threshold is unknown and block G is `MISSING`.

## Safety

- **Local-first**: Pure local computation on supplied annotations
- **Disclaimer**: Every report includes the ClawBio medical disclaimer
- **Audit trail**: Ledger + weights checksum + input checksums in the reproducibility bundle
- **No hallucinated science**: Every threshold is either cited or labelled experimental in `WEIGHTS` or the supplied `--weights` YAML

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT change weights after seeing results, re-order variants manually, or present any candidate as a diagnosis.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- An annotated `candidates.csv` exists
- The request mentions ranking, prioritising or "which variant first"

**Chaining partners**:
- `variant-annotation` / `vcf-annotator` (ClawBio), `gnomad-database` / `ensembl-database` (Google genomics): upstream annotation
- `celltype-variant-weighter`: upstream block T
- `hpo-gene-phenotype-matcher`: upstream block P and inheritance consistency (OMIM/ORPHA via HPO annotations)
- `clinical-variant-prioritizer` (ClawBio): external baseline in `ranker-benchmark`
- `clinpgx`: separate actionability panel in the app (not scored)
- `ranker-benchmark`: calls this skill per case and arm

## Maintenance

- **Review cadence**: Monthly, or on new gnomAD, AlphaMissense or SpliceAI releases
- **Staleness signals**: New gnomAD version (constraint thresholds change); predictor recalibration
- **Deprecation**: Archive if replaced by a calibrated, validated scoring method

## Citations

- Cheng J. et al. (2023) *Accurate proteome-wide missense variant effect prediction with AlphaMissense*. *Science*. Thresholds 0.34 / 0.564
- Jaganathan K. et al. (2019) *Predicting splicing from primary sequence with deep learning*. *Cell*. SpliceAI Δ thresholds
- Karczewski K.J. et al. (2020) *The mutational constraint spectrum quantified from variation in 141,456 humans*. *Nature*. LOEUF, LOFTEE
- Samocha K.E. et al. (2014) *A framework for the interpretation of de novo mutation in human disease*. *Nature Genetics*. Missense Z
- McLaren W. et al. (2016) *The Ensembl Variant Effect Predictor*. *Genome Biology*. Consequence terms
- Corpas M. et al. (2021) *Whole Genome Interpretation for a Family of Five*. *Frontiers in Genetics*. Prioritisation baseline used by ClawBio
