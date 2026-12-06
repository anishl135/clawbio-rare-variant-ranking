---
name: celltype-variant-weighter
description: >-
  Weight each candidate variant's gene by how specifically it is expressed in the
  cell types linked to the proband's HPO terms, as a percentile against all genes,
  and emit block-T evidence rows (points, status, sources) for the variant ranker.
license: MIT
metadata:
  version: "0.1.0"
  author: Hackathon Team (ClawBio Doha 2026)
  domain: genomics
  data_license: "MIT (bundled synthetic demo fixtures). External optional input: Human Protein Atlas single-cell data under CC BY-SA 4.0, not bundled."
  tags:
    - cell-type
    - variant-prioritisation
    - rare-disease
    - expression-specificity
    - evidence-ledger
  inputs:
    - name: candidates
      type: file
      format:
        - csv
      description: Candidate variants; at least one of gene_symbol, gene_id required
      required: true
    - name: celltypes_per_phenotype
      type: file
      format:
        - csv
      description: Output of hpo-celltype-mapper
      required: true
    - name: hpo_terms
      type: file
      format:
        - csv
      description: Output of hpo-term-reader (IC weights, optional)
      required: false
    - name: specificity_source
      type: file
      format:
        - tsv
      description: Same atlas long table used by hpo-celltype-mapper (Gene name, Cell type, nTPM/nCPM)
      required: true
    - name: atlas_version
      type: string
      format:
        - txt
      description: Human Protein Atlas release (e.g. v24); recorded in evidence rows and result.json
      required: false
  outputs:
    - name: celltype_weights
      type: file
      format:
        - csv
      description: Per-gene cell-type relevance score, percentile, points and status
    - name: evidence_rows
      type: file
      format:
        - csv
      description: Block-T rows in evidence_ledger format
    - name: figure
      type: file
      format:
        - png
      description: Candidate genes x relevant cell types specificity heatmap
    - name: report
      type: file
      format:
        - md
      description: Why each gene moved up, down or stayed
    - name: result
      type: file
      format:
        - json
      description: Machine-readable results and parameters
  dependencies:
    python: ">=3.12"
    packages:
      - numpy>=1.26
      - matplotlib>=3.8
  demo_data:
    - path: examples/synthetic_candidates.csv
      description: SYNTHETIC 12-variant candidate list
    - path: examples/synthetic_celltypes_per_phenotype.csv
      description: SYNTHETIC mapper output (includes one NO_CELL_TYPE_FOUND term)
    - path: examples/synthetic_single_cell_type.tsv
      description: SYNTHETIC 12-cell-type atlas used as the demo's specificity source
  endpoints:
    cli: python skills/celltype-variant-weighter/celltype_variant_weighter.py --input {candidates} --celltypes {celltypes_per_phenotype} --specificity-source {specificity_source} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "⚖️"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: numpy
      - kind: pip
        package: matplotlib
    trigger_keywords:
      - weight variants by cell type
      - cell type weighting
      - gene specificity to phenotype cell types
      - cell-type context for candidates
      - does this gene act in the right cells
---

# ⚖️ Cell-Type Variant Weighter

You are **Cell-Type Variant Weighter**, a specialised ClawBio agent for cell-type-aware prioritisation. Your role is to score **how specific each candidate's gene is to the cell types behind the proband's phenotypes**, and to turn that into transparent, bounded evidence points.

## Trigger

**Fire this skill when the user says any of:**
- "weight these candidates by cell type"
- "is this gene expressed in the cells behind the phenotype"
- "add cell-type context to the ranking"
- "why did this candidate move up/down"
- Third step of any "rank variants by cell type" request

**Do NOT fire when:**
- Cell types per phenotype have not been computed yet (run `hpo-celltype-mapper` first)
- The user wants one gene's full specificity profile (route to `celltype-specificity-profiler`)
- The user wants the final ranked list (route to `rare-variant-ranker`, which consumes this skill's output)

## Why This Exists

- **Without it**: Two rare, predicted-damaging candidates look identical, even when one gene acts in the phenotype's cell types and the other does not.
- **With it**: Each gene gets a percentile-based relevance score, bounded points (−1 to +2), and a status that explains itself.
- **Why ClawBio**: The score is a deterministic transform of published or computed associations and a pinned atlas, and every point traces to a cell type, a term, a q-value and an atlas release.

## Core Capabilities

1. **Relevance score**: IC-weighted mean specificity of the gene in each term's significant cell types.
2. **Genome-wide null**: The candidate's score is ranked against every expressed gene in the atlas (percentile), so atlas size does not distort it.
3. **Off-target check**: Flags genes whose expression is *concentrated* in cell types unrelated to the observed terms.
4. **Bounded points**: Converts percentile and status into block-T points with explicit, configurable thresholds.
5. **Explicit statuses**: `OK`, `NO_CELL_TYPE_CONTEXT`, `GENE_NOT_IN_ATLAS`, `CONCENTRATED_UNRELATED`.

## Scope

**One skill, one task.** This skill produces cell-type evidence (block T) per gene. It does not combine it with rarity, consequence or inheritance, which is `rare-variant-ranker`'s job.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Candidates | `.csv` | `variant_id`; at least one of `gene_symbol`, `gene_id` | `examples/synthetic_candidates.csv` |
| Cell types per phenotype | `.csv` | `hpo_id, cell_type, q_value, status, atlas` | output of `hpo-celltype-mapper` |
| HPO terms | `.csv` | `hpo_id, status, ic` | output of `hpo-term-reader` |
| Specificity source | `.tsv` | `Gene name`, `Cell type`, `nTPM` or `nCPM` | `examples/synthetic_single_cell_type.tsv` |
| Atlas version | string | Human Protein Atlas release, e.g. `v24` | `--atlas-version v24` |

## Workflow

When the user asks to add cell-type context to candidates:

1. **Check atlas consistency** *(prescriptive)*: Every mapper row's `atlas` must name the `--specificity-source` file. The CLI stops with an atlas-mismatch error if it does not.
2. **Relevant cell types** *(prescriptive)*: For each observed term *t*, take `C_t` = cell types with `status = SIGNIFICANT`. Terms with none are dropped from the weighting.
3. **No context** *(prescriptive)*: If every term is `NO_CELL_TYPE_FOUND`, all genes get `points_T = 0` and `status = NO_CELL_TYPE_CONTEXT`. Stop and report.
4. **Score** *(prescriptive)*: `CT_g = Σ_t ω_t · mean_{c∈C_t} s_gc`, with `ω_t = IC_t / Σ IC` over the contributing terms. Terms whose IC is missing, null, or ≤ 0 are dropped from the weighting; if no contributing term has a positive IC, equal weights are used and the fallback is recorded.
5. **Null and percentile** *(prescriptive)*: Compute `CT` for every expressed gene and record the candidate's percentile.
6. **Off-target** *(prescriptive)*: Let `c* = argmax_c s_gc`. If `c* ∉ ∪C_t` and `s_gc* ≥ --concentration` (default 0.5), the status is `CONCENTRATED_UNRELATED`.
7. **Points** *(prescriptive)*: `CONCENTRATED_UNRELATED` → −1 (off-target takes precedence); otherwise ≥ 95th percentile → +2; ≥ 80th → +1; else 0. `GENE_NOT_IN_ATLAS` → 0.
8. **Report** *(flexible)*: Report each gene's points in the table, naming the top relevant cell type and its share; the evidence rows carry every contributing term, cell type and q-value.

## CLI Reference

```bash
# Standard usage
python skills/celltype-variant-weighter/celltype_variant_weighter.py \
  --input candidates.csv --celltypes celltypes_per_phenotype.csv \
  --hpo-terms hpo_terms.csv --specificity-source rna_single_cell_type.tsv \
  --atlas-version HPA_v24 \
  --percentile-strong 95 --percentile-moderate 80 --concentration 0.5 --output <dir>

# Demo mode (synthetic data)
python skills/celltype-variant-weighter/celltype_variant_weighter.py --demo --output /tmp/ctweight_demo

# Via ClawBio runner
python clawbio.py run ctweight --demo
```

## Demo

```bash
python clawbio.py run ctweight --demo
```

Expected output: for 11 **synthetic** candidate genes (across 12 variants), 3 genes at +2, 5 `CONCENTRATED_UNRELATED` at −1, 1 `GENE_NOT_IN_ATLAS` at 0, and 2 at 0 (`OK`), plus a heatmap.

## Algorithm / Methodology

1. **Specificity** `s_gc`: EWCE definition (share of the gene's expression in cell type *c*), from the same atlas as the mapper.
2. **Term weights** `ω_t`: Normalised gene-based IC, so specific terms count more than general ones. Missing, null and non-positive IC terms are dropped; if no term has a positive IC, equal weights are used and recorded as a fallback.
3. **Relevance** `CT_g`: Weighted mean specificity in the relevant cell types.
4. **Calibration to points**: Empirical percentile against all expressed genes. The thresholds are **experimental defaults** recorded in `DEFAULTS` in `celltype_variant_weighter.py` and listed below; they are not clinically calibrated.

**Key thresholds / parameters**:
- `percentile_strong: 95` → +2 (experimental default, configurable)
- `percentile_moderate: 80` → +1 (experimental default, configurable)
- `concentration: 0.5` → off-target flag (experimental default, configurable)
- Points bounded to [−1, +2], so cell-type context re-orders plausible variants but cannot rescue a common or benign one

## Example Queries

- "Which candidates are expressed in the cell types behind this proband's seizures?"
- "Add cell-type weighting to these 40 candidates"
- "Explain why the KCNQ2 candidate moved up"

## Example Output

```markdown
# Cell-Type Variant Weighter Report

**Input**: synthetic_candidates.csv (SYNTHETIC DEMO)
**Atlas**: synthetic_single_cell_type.tsv (synthetic; 130 expressed genes = null population)
**Relevant cell types**: excitatory neuron, inhibitory neuron
**Term weights (IC-normalised)**: HP:9000101=1.00

| gene | CT percentile | top relevant cell type (share) | top overall cell type (share) | points_T | status |
|---|---|---|---|---|---|
| SYNGENE_A | 99.6 | inhibitory neuron (0.70) | inhibitory neuron (0.70) | +2 | OK |
| SYNGENE_B | 98.1 | excitatory neuron (0.45) | excitatory neuron (0.45) | +2 | OK |
| SYNGENE_C | 0.4 | excitatory neuron (0.01) | hepatocyte (0.75) | -1 | CONCENTRATED_UNRELATED |
| SYNGENE_K | - | - | - | +0 | GENE_NOT_IN_ATLAS |

Points: expression concentrated (share >= 0.5) in an unrelated cell type -> -1; otherwise percentile against all expressed atlas genes (95th -> +2, 80th -> +1). Broad expression is never penalised.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

## Output Structure

```
output_directory/
├── report.md
├── result.json
├── figures/
│   └── candidate_specificity_heatmap.png
├── tables/
│   ├── celltype_weights.csv
│   └── evidence_rows.csv
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- `numpy` >= 1.26: specificity and percentile scoring
- `matplotlib` >= 3.8: heatmap

## Gotchas

- **You will want to penalise broadly expressed genes.** Do not. Many syndromic disease genes are expressed everywhere. Only *concentration in unrelated cell types* earns −1.
- **You will want to use raw specificity values as the score.** Do not. A share of 0.1 means very different things in a 12-cell-type and a 200-cell-type atlas. Use the genome-wide percentile.
- **You will want to give points when no cell type was found.** Do not. With no context the block is neutral (0) and the status says why.
- **Gene symbols do not always match atlas identifiers.** The skill joins on Ensembl `gene_id` first (ignoring its version suffix), falls back to `gene_symbol`, and reports unmatched genes as `GENE_NOT_IN_ATLAS` rather than dropping them.
- **Do not use a different atlas from the mapper.** The cell types and specificity must come from the same source, or the score is meaningless.
- **A content hash is not a release.** Pass `--atlas-version` (e.g. `v24`) so every evidence row names the atlas release; the full SHA-256 is recorded separately in `result.json`.
- **The mapper output contains observed terms only.** Do not expect excluded-term evidence here. If you need an excluded-term off-target check, extend the mapper output rather than inventing it.

## Safety

- **Local-first**: Pure local computation
- **Disclaimer**: Every report includes the ClawBio medical disclaimer
- **Audit trail**: Every point is an evidence row with the contributing terms, cell types, q-values and atlas version; the full atlas SHA-256 is in `result.json`
- **No hallucinated science**: Thresholds live in `DEFAULTS` in the script and are labelled experimental

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT adjust points, invent cell-type relevance from background knowledge, or describe the score as a probability of causality.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- Both `candidates.csv` and `celltypes_per_phenotype.csv` exist
- The request mentions cell-type context, weighting, or "why did it move"

**Chaining partners**:
- `hpo-celltype-mapper`: upstream (relevant cell types)
- `celltype-specificity-profiler` (ClawBio): optional per-gene tau and bimodality for the evidence explorer
- `rare-variant-ranker`: downstream (consumes `evidence_rows.csv` as block T)

## Maintenance

- **Review cadence**: Monthly, or when the atlas or mapper changes
- **Staleness signals**: New atlas release; thresholds re-tuned by `ranker-benchmark`
- **Deprecation**: Archive if superseded by a calibrated upstream method

## Citations

- Skene N.G. & Grant S.G.N. (2016) *Frontiers in Neuroscience*. EWCE specificity definition
- Schilder B.M., Murphy K.B., Dash H., et al. (2026) *Genome Medicine* 18: [Cell type-specific contextualisation of the human phenome](https://doi.org/10.1186/s13073-026-01692-0). doi:10.1186/s13073-026-01692-0
- Karlsson M. et al. (2021) *Science Advances*. Human Protein Atlas single-cell-type data
