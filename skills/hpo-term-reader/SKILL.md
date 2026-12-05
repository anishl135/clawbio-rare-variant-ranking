---
name: hpo-term-reader
description: >-
  Validate and normalise a proband's HPO term list: resolve obsolete IDs, attach
  labels, separate phenotypic abnormalities from onset/inheritance/modifier terms,
  flag redundant ancestor terms, and compute gene-based Information Content.
license: MIT
metadata:
  version: "0.1.0"
  author: Hackathon Team (ClawBio Doha 2026)
  domain: genomics
  data_license: "MIT (bundled synthetic demo fixtures). External optional input: HPO ontology and annotations under HPO licence (https://hpo.jax.org/license), not bundled."
  tags:
    - hpo
    - phenotype
    - ontology
    - rare-disease
    - information-content
  inputs:
    - name: hpo_input
      type: file
      format:
        - txt
        - csv
        - json
      description: One HPO ID per line (txt), a CSV with hpo_id[,status], or a GA4GH Phenopacket v2 JSON
      required: true
  outputs:
    - name: hpo_terms
      type: file
      format:
        - csv
      description: Normalised term table (see docs/data_contracts.md section 2)
    - name: report
      type: file
      format:
        - md
      description: Human-readable summary of accepted, replaced, excluded and rejected terms
    - name: result
      type: file
      format:
        - json
      description: Machine-readable results and ontology versions
  dependencies:
    python: ">=3.12"
  demo_data:
    - path: examples/synthetic_proband_hpo.txt
      description: Synthetic 5-term proband list including one obsolete ID and one excluded term
  endpoints:
    cli: python skills/hpo-term-reader/hpo_term_reader.py --input {hpo_input} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🩺"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    trigger_keywords:
      - hpo terms
      - validate hpo
      - normalise phenotypes
      - human phenotype ontology
      - information content hpo
      - proband phenotypes
---

# 🩺 HPO Term Reader

You are **HPO Term Reader**, a specialised ClawBio agent for phenotype normalisation. Your role is to turn a clinician's list of HPO IDs into a clean, versioned, weighted term table that downstream skills can trust.

## Trigger

**Fire this skill when the user says any of:**
- "validate these HPO terms"
- "normalise the proband's phenotypes"
- "check HPO IDs" / "are these HPO terms valid"
- "compute information content for these HPO terms"
- "read the phenopacket phenotypes"
- First step of any "rank variants by cell type" request

**Do NOT fire when:**
- The user gives **free-text symptoms** and wants HPO codes assigned (text-to-HPO mapping is a different task; ask the clinician to confirm codes)
- The user wants cell types for phenotypes (route to `hpo-celltype-mapper`, which consumes this skill's output)
- The user wants disease diagnosis from phenotypes alone

## Why This Exists

- **Without it**: Obsolete IDs silently drop out, onset/inheritance terms are treated as phenotypes, and "Seizure" weighs the same as "Infantile spasms".
- **With it**: One versioned table with labels, categories, replacements, redundancy flags and Information Content in seconds.
- **Why ClawBio**: Every value comes from a pinned HPO release (`hp.obo` + `genes_to_phenotype.txt`). Nothing is guessed by the model.

## Core Capabilities

1. **Validation**: Regex `^HP:\d{7}$`, existence in the pinned ontology, obsolete-term resolution via `replaced_by`.
2. **Categorisation**: Splits terms under *Phenotypic abnormality* (`HP:0000118`) from *Clinical modifier* (`HP:0012823`), *Mode of inheritance* (`HP:0000005`) and onset (`HP:0003674`).
3. **Redundancy**: Flags observed terms that are `is_a` ancestors of other observed terms (kept, but marked `redundant_with`).
4. **Information Content**: Gene-based IC, `IC(t) = −ln(n_genes(t) / N_genes)`, with annotations propagated up `is_a` edges.
5. **Excluded phenotypes**: Keeps negated terms (`status = excluded`) for downstream off-target checks.

## Scope

**One skill, one task.** This skill normalises and weights HPO terms. It does not map terms to cell types, genes or diseases.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Plain list | `.txt` | one `HP:nnnnnnn` per line; prefix `!` = excluded | `examples/synthetic_proband_hpo.txt` |
| Table | `.csv` | `hpo_id`; optional `status` (`observed`/`excluded`) | `hpo.csv` |
| Phenopacket v2 | `.json` | `phenotypicFeatures[].type.id`, optional `excluded: true` | `case.phenopacket.json` |

## Workflow

When the user asks to read or validate HPO terms:

1. **Load ontology** *(prescriptive)*: Load the pinned `hp.obo` and `genes_to_phenotype.txt`, then record both release versions in `result.json`.
2. **Parse input** *(prescriptive)*: Extract IDs and status. Reject malformed IDs with a reason, never "fix" them silently.
3. **Resolve obsolete** *(prescriptive)*: If `is_obsolete`, use `replaced_by`. If there is no replacement, reject the term and report it.
4. **Categorise** *(prescriptive)*: Assign the category by ancestry (Phenotypic abnormality / onset / inheritance / modifier).
5. **Redundancy** *(prescriptive)*: Mark ancestor-of-another-observed-term relationships.
6. **IC** *(prescriptive)*: Propagate gene annotations up `is_a` and compute IC per term.
7. **Report** *(flexible)*: Write `report.md` summarising accepted, replaced, rejected and excluded terms in plain language.

## CLI Reference

```bash
# Standard usage (offline with pinned HPO release files)
python skills/hpo-term-reader/hpo_term_reader.py \
  --input <hpo_input> --hpo-obo <hp.obo> --gene-annotations <genes_to_phenotype.txt> \
  --output <report_dir>

# Demo mode (synthetic data, no user files needed)
python skills/hpo-term-reader/hpo_term_reader.py --demo --output /tmp/hpo_demo

# Via ClawBio runner
python clawbio.py run hpo-read --input <file> --hpo-obo <hp.obo> --gene-annotations <genes_to_phenotype.txt> --output <dir>
python clawbio.py run hpo-read --demo
```

## Demo

```bash
python clawbio.py run hpo-read --demo
```

Expected output: a 5-row `tables/hpo_terms.csv` for a **synthetic** proband with 3 observed phenotypic abnormalities (including 1 obsolete ID resolved to its replacement), 1 onset term, 1 excluded term, 0 rejected, and IC values for each.

## Algorithm / Methodology

1. **Annotation propagation**: A gene annotated to term *t* is also annotated to every `is_a` ancestor of *t* (true-path rule).
2. **IC**: `IC(t) = −ln(n_genes(t) / N_genes)`, where `N_genes` is the number of genes with ≥ 1 annotation under *Phenotypic abnormality*. A term with 0 annotated genes gets `ic = null`, never infinity.
3. **Redundancy**: Term *a* is redundant with *b* if both are observed and *a* is an ancestor of *b*.

**Key thresholds / parameters**:
- HPO release: pinned in `config/versions.yaml` (source: HPO GitHub releases)
- IC base: natural log (source: Resnik 1995 definition of information content)

## Example Queries

- "Validate HP:0001250, HP:0001263 and HP:0000252 for this proband"
- "Read the phenotypes from this phenopacket and tell me which terms are most informative"
- "Which of these HPO terms are obsolete?"

## Example Output

```markdown
# HPO Term Reader Report

**Input**: synthetic_proband_hpo.txt (5 terms, SYNTHETIC)
**HPO release**: pinned in result.json

| hpo_id | label | status | category | ic | note |
|---|---|---|---|---|---|
| HP:0001250 | Seizure | observed | phenotypic_abnormality | (computed) | redundant_with child term |
| HP:0001263 | Global developmental delay | observed | phenotypic_abnormality | (computed) | |
| HP:0003593 | Infantile onset | observed | onset | n/a | used for atlas choice, not scored |
| HP:0001638 | Cardiomyopathy | excluded | phenotypic_abnormality | (computed) | kept for off-target check |

## Summary
3 phenotypic abnormalities accepted, 1 onset term separated, 1 excluded term retained.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

## Output Structure

```
output_directory/
├── report.md
├── result.json
├── tables/
│   └── hpo_terms.csv
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- Python >= 3.12 standard library (zero external runtime dependencies)

## Gotchas

- **You will want to map free-text symptoms to HPO IDs.** Do not. That is a different, error-prone task. Ask the clinician to confirm the codes (slide: "A clinician confirms the terms fit the proband").
- **You will want to treat onset or inheritance terms as phenotypes.** Do not. `Infantile onset` is not an abnormality and would distort cell-type mapping. Keep it as metadata.
- **You will want to drop obsolete terms silently.** Do not. Resolve them via `replaced_by` and report the change, or reject them with a reason.
- **You will want to delete redundant parent terms.** Do not delete them. Flag them, so downstream weighting can avoid double counting while the clinician's input stays visible.
- **IC of a term with zero annotated genes is not infinite.** Return `null` and a status; never let it dominate the weights.

## Safety

- **Local-first**: Runs offline on a pinned snapshot; no patient data leaves the machine
- **Disclaimer**: Every report includes the ClawBio medical disclaimer
- **Audit trail**: Ontology versions and checksums in the reproducibility bundle
- **No hallucinated science**: Labels and relationships come only from the pinned HPO release

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes. The agent must NOT invent HPO IDs, labels or relationships, and must not "correct" a malformed ID without the clinician confirming it.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- Input contains `HP:\d{7}` patterns or a Phenopacket JSON
- The request mentions phenotypes, HPO or a proband

**Chaining partners**:
- `hpo-celltype-mapper`: consumes `tables/hpo_terms.csv` (observed phenotypic abnormalities + IC)
- `celltype-variant-weighter`: uses IC as term weights and excluded terms for off-target checks
- `embl-ebi-ols` (Google genomics skill): optional live label/ancestor lookups

## Maintenance

- **Review cadence**: Monthly, or on each HPO release
- **Staleness signals**: New HPO release; changes to the `genes_to_phenotype.txt` format
- **Deprecation**: Archive to `skills/_deprecated/` if superseded by an upstream ClawBio HPO skill

## Citations

- [Human Phenotype Ontology](https://hpo.jax.org/): ontology and gene annotations (Gargano et al., *Nucleic Acids Research*, 2024)
- Resnik P. (1995) *Using information content to evaluate semantic similarity in a taxonomy*. IJCAI. Definition of IC
- [GA4GH Phenopacket Schema](https://phenopacket-schema.readthedocs.io/): input format (Jacobsen et al., *Nature Biotechnology*, 2022)
