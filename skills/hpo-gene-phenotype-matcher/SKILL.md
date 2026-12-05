---
name: hpo-gene-phenotype-matcher
description: >-
  Score how well each candidate gene's known disease phenotypes (HPO annotations
  of OMIM, Orphanet and DECIPHER diseases) match a proband's HPO terms using
  IC-based semantic similarity against a genome-wide null, and report each gene's
  disease modes of inheritance for genotype-consistency checks.
license: MIT
metadata:
  version: "0.1.0"
  author: Hackathon Team (ClawBio Doha 2026)
  domain: genomics
  data_license: "MIT (bundled synthetic demo fixtures). External optional input: HPO annotations under HPO licence (https://hpo.jax.org/license), not bundled. OMIM/ORPHA identifiers are used only as they appear in HPO files; no OMIM-licensed files are bundled."
  tags:
    - hpo
    - omim
    - orphanet
    - phenotype-similarity
    - mode-of-inheritance
    - rare-disease
  inputs:
    - name: hpo_terms
      type: file
      format:
        - csv
      description: Output of hpo-term-reader (observed phenotypic-abnormality terms + IC)
      required: true
    - name: candidates
      type: file
      format:
        - csv
      description: Candidate variants (gene_symbol / gene_id, inheritance)
      required: true
    - name: hpo_annotations
      type: directory
      description: Pinned HPO release files (hp.obo, phenotype.hpoa, genes_to_disease.txt, genes_to_phenotype.txt)
      required: false
  outputs:
    - name: gene_phenotype_match
      type: file
      format:
        - csv
      description: Per gene similarity, percentile, best-matching disease, matched term pairs, block-P points
    - name: moi_consistency
      type: file
      format:
        - csv
      description: Per variant disease modes of inheritance and genotype consistency status
    - name: evidence_rows
      type: file
      format:
        - csv
      description: Block-P rows in evidence_ledger format
    - name: report
      type: file
      format:
        - md
      description: Per-gene explanation naming the matched diseases and phenotypes
    - name: result
      type: file
      format:
        - json
      description: Machine-readable results and HPO release version
  dependencies:
    python: ">=3.12"
  demo_data:
    - path: examples/synthetic_proband_hpo.txt
      description: SYNTHETIC proband HPO list
    - path: examples/synthetic_hp.obo
      description: SYNTHETIC mini-ontology and annotations (11 genes, 9 diseases)
    - path: examples/synthetic_phenotype.hpoa
      description: SYNTHETIC disease phenotype and inheritance annotations
    - path: examples/synthetic_genes_to_disease.txt
      description: SYNTHETIC gene-to-disease links
    - path: examples/synthetic_candidates.csv
      description: SYNTHETIC candidates including MOI-inconsistent variants
  endpoints:
    cli: python skills/hpo-gene-phenotype-matcher/hpo_gene_phenotype_matcher.py --input {hpo_terms} --candidates {candidates} --hpo-snapshot {hpo_annotations} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧩"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    trigger_keywords:
      - gene phenotype match
      - hpo similarity
      - omim phenotype match
      - does this gene fit the phenotype
      - mode of inheritance check
      - phenotype driven gene ranking
---

# 🧩 HPO Gene–Phenotype Matcher

You are **HPO Gene–Phenotype Matcher**, a specialised ClawBio agent for phenotype-driven gene evidence. Your role is to score **how well each candidate gene's known disease phenotypes match the proband's HPO terms**, and to check **whether the variant's genotype fits the gene's disease mode of inheritance**.

## Trigger

**Fire this skill when the user says any of:**
- "does this gene fit the patient's phenotype"
- "match HPO terms to candidate genes"
- "which OMIM / Orphanet diseases match this proband"
- "phenotype similarity for these genes"
- "is the inheritance consistent with the gene's disease"

**Do NOT fire when:**
- The user wants cell types for phenotypes (route to `hpo-celltype-mapper`)
- The user wants a differential diagnosis or disease prediction for the patient (out of scope; research prioritisation only)
- The user wants OMIM clinical synopses or licensed OMIM files (not bundled; see Gotchas)
- HPO terms are unvalidated (run `hpo-term-reader` first)

## Why This Exists

- **Without it**: Variant ranking ignores whether a gene is already known to cause phenotypes like the proband's, or whether a heterozygous variant can explain a recessive-only disease.
- **With it**: Each gene gets an IC-weighted similarity score, a genome-wide percentile, the best-matching OMIM/ORPHA disease with matched term pairs, and an inheritance-consistency status.
- **Why ClawBio**: Built only from a pinned HPO release (`phenotype.hpoa`, `genes_to_disease.txt`), with every match traceable to disease IDs and term pairs.

## Core Capabilities

1. **Gene → disease → phenotypes**: Gene-to-disease links from `genes_to_disease.txt`; disease phenotypes from `phenotype.hpoa` (aspect `P`).
2. **Semantic similarity**: Resnik best-match average (proband → disease), maximised over the gene's diseases.
3. **Genome-wide null**: The same score for every annotated gene gives a percentile, so terms with many annotations don't inflate scores.
4. **Mode of inheritance**: Disease inheritance from `phenotype.hpoa` (aspect `I`, e.g. `HP:0000006` autosomal dominant, `HP:0000007` autosomal recessive, `HP:0001417` X-linked).
5. **Genotype consistency**: `CONSISTENT`, `INCONSISTENT` or `UNKNOWN`, e.g. `inherited_het` in a gene whose diseases are all autosomal recessive → `INCONSISTENT`.
6. **Novel-gene mode**: `--mask-genes` hides named genes' annotations, to simulate an as-yet-undescribed disease gene (used by `ranker-benchmark`).

## Scope

**One skill, one task.** This skill produces phenotype-match (block P) and inheritance-consistency evidence per candidate. It does not map cell types, combine evidence, or diagnose.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| HPO terms | `.csv` | `hpo_id, status, category, ic` | output of `hpo-term-reader` |
| Candidates | `.csv` | `variant_id, gene_symbol` (+ `gene_id`, `inheritance`) | `examples/synthetic_candidates.csv` |
| HPO snapshot | directory or individual files | `hp.obo`, `phenotype.hpoa`, `genes_to_disease.txt` | `examples/synthetic_hp.obo` |

## Workflow

When the user asks whether candidate genes fit the phenotype:

1. **Load snapshot** *(prescriptive)*: Load the pinned HPO files and record their release version and checksums.
2. **Gene → diseases** *(prescriptive)*: Map each candidate gene to its OMIM:/ORPHA:/DECIPHER: diseases. Genes without diseases get `NO_DISEASE_ANNOTATION`.
3. **Similarity** *(prescriptive)*: For each disease *d*, compute `BMA(P→d) = mean_{t∈P} max_{u∈d} IC(MICA(t,u))`. The gene score is the maximum over its diseases.
4. **Null and percentile** *(prescriptive)*: Score every annotated gene and record the candidate's percentile.
5. **Points** *(prescriptive)*: ≥ 99th percentile → +2; ≥ 90th → +1; otherwise 0; `NO_DISEASE_ANNOTATION` → 0 (never negative).
6. **Inheritance** *(prescriptive)*: Collect aspect-`I` terms of the gene's diseases and compare them with the variant's `inheritance`, using the consistency table below.
7. **Report** *(flexible)*: Name the best-matching disease ID and the top matched term pairs, in plain language.

**Consistency table** (variant `inheritance` vs the gene's disease MOIs):

| inheritance | `CONSISTENT` when | `INCONSISTENT` when | otherwise |
|---|---|---|---|
| `de_novo` | AD or XL | AR only | `UNKNOWN` if no MOI |
| `biallelic_hom`, `compound_het` | AR | no AR (AD/XL only) | `UNKNOWN` if no MOI |
| `hemizygous` | XL | no XL (AD/AR only) | `UNKNOWN` if no MOI |
| `inherited_het` | AD or XL | AR only | `UNKNOWN` if no MOI |
| `unknown` | — | — | `UNKNOWN` |

A gene with no aspect-`I` MOI term is `UNKNOWN`, not consistent. Reduced penetrance is not modelled.

## CLI Reference

```bash
# Standard usage
python skills/hpo-gene-phenotype-matcher/hpo_gene_phenotype_matcher.py \
  --input hpo_terms.csv --candidates candidates.csv \
  --hpo-snapshot data/hpo/<release>/ --output <dir>

# Novel-gene simulation (benchmark)
python skills/hpo-gene-phenotype-matcher/hpo_gene_phenotype_matcher.py ... --mask-genes SCN1A

# Demo mode (synthetic data)
python skills/hpo-gene-phenotype-matcher/hpo_gene_phenotype_matcher.py --demo --output /tmp/hpo_match_demo

# Via ClawBio runner
python clawbio.py run hpo-match --demo
```

## Demo

```bash
python clawbio.py run hpo-match --demo
```

Expected output: 11 **synthetic** genes scored across 12 **synthetic** candidates (2 `NO_DISEASE_ANNOTATION`), and 2 variants flagged `INCONSISTENT` (heterozygous in AR-only genes).

## Algorithm / Methodology

1. **IC**: Annotation-frequency IC over diseases, `IC(t) = −ln(n_diseases(t) / N_diseases)`, with annotations propagated up `is_a`.
2. **MICA**: The most informative common ancestor of two terms in the `is_a` hierarchy.
3. **Resnik BMA**: The proband-to-disease average of best matches (asymmetric, so terms the disease has but the proband lacks don't penalise).
4. **Calibration**: The percentile against all annotated genes; the point thresholds are **experimental defaults** in `POINTS` in `hpo_gene_phenotype_matcher.py`.

**Key thresholds / parameters**:
- Similarity measure: Resnik with best-match average (source: Köhler et al., *AJHG*, 2009, Phenomizer)
- MOI terms: `HP:0000006`, `HP:0000007`, `HP:0001417` and descendants (source: HPO *Mode of inheritance* subontology)
- `percentile_strong: 99`, `percentile_moderate: 90`: experimental defaults, configurable

## Example Queries

- "Which candidate genes best match seizures and developmental delay?"
- "Is the heterozygous variant in this gene consistent with its known diseases?"
- "Show the OMIM diseases behind this gene's phenotype match"

## Example Output

```markdown
# HPO Gene-Phenotype Matcher Report

**Input**: synthetic_proband_hpo.txt (SYNTHETIC DEMO)
**HPO annotations**: synthetic-demo-2026-12-05 (phenotype.hpoa synthetic-demo-2026-12-05)
**Proband terms**: HP:9000101 (SYNTHETIC seizure), HP:9000102 (SYNTHETIC focal seizure), HP:9000103 (SYNTHETIC developmental delay)
**Null population**: 49 genes with annotated diseases

| gene | best disease | similarity | percentile | points_P | disease MOI | status |
|---|---|---|---|---|---|---|
| SYNGENE_A | SYNDIS:0001 | 2.065 | 98.0 | +1 | AD | OK |
| SYNGENE_B | SYNDIS:0002 | 1.220 | 85.7 | +0 | AD | OK |
| SYNGENE_C | SYNDIS:0003 | 0.000 | 28.6 | +0 | AR | OK |
| SYNGENE_D | - | 0.000 | - | +0 | - | NO_DISEASE_ANNOTATION |
| SYNGENE_E | SYNDIS:0004 | 2.065 | 98.0 | +1 | AD | OK |
| SYNGENE_K | - | 0.000 | - | +0 | - | NO_DISEASE_ANNOTATION |

## Inheritance consistency

| variant | gene | genotype | disease MOI | status |
|---|---|---|---|---|
| SYN_V002 | SYNGENE_C | inherited_het | AR | INCONSISTENT |
| SYN_V003 | SYNGENE_A | de_novo | AD | CONSISTENT |
| SYN_V005 | SYNGENE_F | inherited_het | AR | INCONSISTENT |
| SYN_V006 | SYNGENE_G | inherited_het | XL | CONSISTENT |
| SYN_V010 | SYNGENE_C | unknown | AR | UNKNOWN |

## Top matched phenotype pairs

- **SYNGENE_A**: proband `HP:9000102` matches disease term `HP:9000102`; MICA `HP:9000102`, IC 3.1987
- **SYNGENE_I**: proband `HP:9000101` matches disease term `HP:9000104`; MICA `HP:9000100`, IC 0.8473

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

## Output Structure

```
output_directory/
├── report.md
├── result.json
├── tables/
│   ├── gene_phenotype_match.csv
│   ├── moi_consistency.csv
│   └── evidence_rows.csv
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

`gene_phenotype_match.csv` carries a compact `matched_pairs` column; `result.json` has the full pair objects.

## Dependencies

**Required**:
- Python >= 3.12 standard library (zero external runtime dependencies)

## Gotchas

- **You will want to download OMIM `genemap2.txt` or clinical synopses.** Do not bundle or require them. OMIM files need a licence. Use the OMIM/ORPHA identifiers that already appear in HPO's freely available annotation files.
- **You will want to penalise genes with no known disease.** Do not. No annotation means "not yet described", which is exactly where novel disease genes come from. It scores 0 and says so.
- **You will want to zero a de novo variant in an AR gene.** Flag it `INCONSISTENT` and let the ranker apply the documented rule. Do not silently drop it: a second hit may be undetected.
- **You will want to use a symmetric similarity.** Do not. Proband → disease BMA avoids penalising a disease for features the proband hasn't developed (yet).
- **Phenotype match and cell-type context share HPO gene annotations.** They are not independent. `ranker-benchmark` reports arms with and without each block, and in novel-gene mode, for this reason.
- **A gene with no MOI annotation is `UNKNOWN`, not `CONSISTENT`.** Do not treat missing inheritance data as evidence for the genotype. Reduced penetrance is not modelled here.
- **Prefer `gene_id` over a stale gene symbol.** The matcher joins `gene_id` (normalising `NCBIGene:` and Ensembl versions) before falling back to `gene_symbol`.

## Safety

- **Local-first**: Pure local computation on a pinned snapshot
- **Disclaimer**: Every report includes the ClawBio medical disclaimer
- **Audit trail**: HPO release, phenotype.hpoa version, input SHA-256 values and matched term pairs in outputs; the reproducibility checksums cover every output file
- **No hallucinated science**: Diseases, phenotypes and inheritance only from the pinned HPO files

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT name a diagnosis, add diseases from memory, or override consistency statuses.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- A validated `hpo_terms.csv` and candidate genes exist
- The request mentions OMIM, Orphanet, phenotype match or inheritance consistency

**Chaining partners**:
- `hpo-term-reader`: upstream terms
- `rare-variant-ranker`: consumes `evidence_rows.csv` (block P) and `moi_consistency.csv` (block I rule)
- `ranker-benchmark`: uses `--mask-genes` for novel-gene simulation
- `clinical-variant-prioritizer` (ClawBio): complementary panel-based screen

## Maintenance

- **Review cadence**: On each HPO release (annotations change frequently)
- **Staleness signals**: New `phenotype.hpoa`; changes to the file format or MOI subontology
- **Deprecation**: Archive if an upstream ClawBio phenotype-matching skill supersedes it

## Citations

- Gargano M.A. et al. (2024) *The Human Phenotype Ontology in 2024: phenotypes around the world*. *Nucleic Acids Research*. Ontology and annotations
- Köhler S. et al. (2009) *Clinical diagnostics in human genetics with semantic similarity searches in ontologies*. *American Journal of Human Genetics*. Resnik/BMA phenotype matching
- Resnik P. (1995) *Using information content to evaluate semantic similarity in a taxonomy*. IJCAI
- [OMIM](https://omim.org/) and [Orphanet](https://www.orpha.net/): disease identifiers as referenced by HPO annotations
