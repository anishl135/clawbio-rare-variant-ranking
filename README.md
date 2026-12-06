# ClawBio Doha hackathon · Rare-variant prioritization

This project takes a **GRCh38 candidate VCF** and the proband’s **Human Phenotype Ontology (HPO) terms** and produces a ranked HTML report. It shows which cell types were associated with each phenotype, how cell-type expression changed the baseline ranking, and which evidence contributed to each score. The workflow starts with existing variant calls and uses ClawBio’s Ensembl VEP annotator.

## Choose a branch

| Branch | What it contains |
| --- | --- |
| [`main`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/main) | The public starting point with this guide and a runnable snapshot of the combined workflow. |
| [`hackathon/integration`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/hackathon/integration) | The working branch for combining and testing changes across skills. It includes the VCF bridge, runner, and VEP fix. |
| [`feat/hpo-term-reader`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/feat/hpo-term-reader) | Validates and normalizes observed and excluded HPO terms. |
| [`feat/hpo-gene-phenotype-matcher`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/feat/hpo-gene-phenotype-matcher) | Matches HPO terms to candidate gene and disease annotations and checks inheritance consistency. |
| [`feat/hpo-celltype-mapper`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/feat/hpo-celltype-mapper) | Maps observed phenotypes to cell types and reports association statistics. |
| [`feat/celltype-variant-weighter`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/feat/celltype-variant-weighter) | Uses cell-type expression specificity to assign evidence points. |
| [`feat/rare-variant-ranker`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/feat/rare-variant-ranker) | Compares baseline and cell-type rankings and writes the evidence ledger and HTML report. |
| [`feat/ranker-benchmark`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/feat/ranker-benchmark) | Evaluates scoring arms across cases. For upstream review, review this branch after the mapper, weighter, matcher, and ranker it exercises. |
| [`codex/fix-vep-allele-matching`](https://github.com/anishl135/clawbio-rare-variant-ranking/tree/codex/fix-vep-allele-matching) | Standalone fix for submitting indels to VEP and matching returned annotations by allele. |

The feature branches are review branches. A single checkout of `main` is enough to run the demo. The base project, its installation guide, and its contribution process are documented upstream. [Upstream ClawBio](https://github.com/ClawBio/ClawBio)

## Run the full workflow

Use Linux with Bash, Git, [uv](https://docs.astral.sh/uv/getting-started/installation/), and network access to Ensembl VEP. The project requires Python 3.12 or newer. The runner submits variant coordinates and alleles to Ensembl for annotation. HPO and inheritance files are processed locally. Use public variants for this hosted-annotation workflow.

```bash
git clone --branch main https://github.com/anishl135/clawbio-rare-variant-ranking.git
cd clawbio-rare-variant-ranking
uv sync --extra region-fetch
```

Put the four HPO files from the **same** release in `data/hpo/`: `hp.obo`, `genes_to_phenotype.txt`, `phenotype.hpoa`, and `genes_to_disease.txt`. Unzip the Human Protein Atlas (HPA) single-cell RNA expression table to `data/hpa/rna_single_cell_type.tsv`. The COG8 run used HPO `v2026-09-01`. Save the reference versions alongside your run if you need to reproduce it. [HPO release files](https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2026-09-01) · [HPA single-cell downloads](https://www.proteinatlas.org/humanproteome/single%2Bcell/single%2Bcell%2Btype/data) · [HPA TSV archive](https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip)

Supply a candidate `.vcf` or `.vcf.gz` on **GRCh38** and the case’s HPO file. The runner uses GRCh38 coordinates as supplied, so convert and verify a GRCh37 callset before running. The simplest HPO input is one `HP:#######` ID per line, with `!` before an excluded finding. HPO CSV and JSON inputs are also supported. [HPO input formats](skills/hpo-term-reader/SKILL.md)

```bash
bash scripts/run_vcf_case.sh /path/to/case.grch38.vcf /path/to/hpo.txt \
  --output ./demo-run
```

The output directory must be new. Omit `--output` for an automatically created temporary directory. Set `CLAWBIO_REFERENCE_DATA` to use a reference directory other than `data/`. Add `--inheritance /path/to/inheritance.csv` when you have verified inheritance evidence. Use the header `variant_id,inheritance` and match the bridge’s `chrom:pos:ref:alt` identifiers. [Runner details](docs/rare-variant-workflow.md) · [Candidate and evidence contracts](docs/data_contracts.md)

## What the workflow does

1. **Annotate the VCF.** ClawBio calls Ensembl VEP and checks that each parsed allele received a successful annotation. The bridge converts the VEP table to the ranker’s candidate CSV and adds optional inheritance evidence.
2. **Normalize and match phenotypes.** The HPO reader validates IDs and preserves observed and excluded findings. The matcher compares the findings with gene–disease annotations and supplies inheritance-consistency evidence.
3. **Map phenotypes to cell types.** The end-to-end runner tests HPO gene sets against HPA expression using seeded, expression-matched random gene sets, with a normal approximation for large gene sets. Benjamini–Hochberg controls the false discovery rate across the run’s term–cell-type tests. These statistics describe enrichment, and the mapper records terms with no qualifying association. [Mapper methodology](skills/hpo-celltype-mapper/SKILL.md)
4. **Weight and rank.** The baseline sums rarity, consequence, gene constraint and inheritance points. The cell-type ranking adds expression-specificity points. Missing inputs score zero and are marked in the ledger. The runner verifies ledger totals and report checksums. The report uses deterministic points for prioritization. [Ranker methodology](skills/rare-variant-ranker/SKILL.md)

| Output under `demo-run/` | What to inspect |
| --- | --- |
| `annotation/tables/annotated_variants.tsv` | Allele-level VEP status, consequence, transcript HGVS and available database fields. |
| `candidates.csv` | What crossed the bridge into ranking. |
| `celltypes/tables/celltypes_per_phenotype.csv` | Phenotype-to-cell-type links with p-values, FDR-adjusted q-values, or a status explaining missing associations. |
| `ranked/report.html` | Final report comparing baseline and cell-type ranks. Open this first for the demo. |
| `ranked/tables/ranked_variants.csv` and `ranked/tables/evidence_ledger.csv` | Variant scores, evidence sources, and missing scoring blocks. |

## Published COG8 demo

We reconstructed a GRCh38 sites-only VCF from the two published alleles and used the observed and excluded HPO terms in `0.1.27/COG8/PMID_17331980_patient.json` from Phenopacket Store. For the scores below, the inheritance CSV supplied `compound_het` for both alleles based on the published case. The case files are obtained separately from the repository. [Phenopacket Store 0.1.27](https://github.com/monarch-initiative/phenopacket-store/releases/tag/0.1.27) · [Kranz et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17331980/)

| GRCh38 variant ID | Paper finding | VEP transcript result | Report rank and points |
| --- | --- | --- | --- |
| `chr16:69334520:C:T` | `IVS3+1G>A` splice-site change | `c.1413+1G>A`, splice donor | 1 · 5.5 |
| `chr16:69330989:GAA:G` | Deletion of two bases at coding positions 1687–1688 | `c.1687_1688del`, frameshift | 2 · 4.0 |

To rebuild the HPO input, download `all_phenopackets.zip` from that release and extract the terms with `unzip` and `jq`. For the VCF, use one sites-only record per row above, splitting each variant ID into `CHROM`, `POS`, `REF`, and `ALT`. Keep the full string in the VCF’s `ID` column. The optional inheritance CSV has those same two IDs and `compound_het` in the inheritance column.

```bash
unzip -p all_phenopackets.zip 0.1.27/COG8/PMID_17331980_patient.json |
  jq -r '.phenotypicFeatures[] | (if .excluded then "!" else "" end) + .type.id' \
  > cog8.hpo.txt

bash scripts/run_vcf_case.sh cog8.grch38.vcf cog8.hpo.txt \
  --inheritance cog8.inheritance.csv --output ./cog8-demo
```

Both variants received successful VEP annotations and matched the published alleles. The ledger shows missing gene-constraint evidence for both and missing gnomAD rarity evidence for the deletion. Cell-type points were zero for both and the ranks stayed the same. This demonstration verifies that the pipeline carries both known input alleles through to the report. It uses a two-variant candidate list, so accuracy on an unfiltered exome is a separate evaluation.

In IGV, a GRCh38 VCF track can show the two calls. To inspect depth, allele support, and read alignments, load an indexed BAM or CRAM with the matching reference. The published-case demo uses a sites-only VCF, so read-level evidence and phasing were outside the demo.

## Run the benchmark separately

```bash
uv run python skills/ranker-benchmark/ranker_benchmark.py --demo --output ./benchmark-demo
```

The benchmark demo uses synthetic cases. The benchmark compares scoring arms on paired candidate sets using Wilcoxon signed-rank tests and a case bootstrap for differences in top-k performance. Its gene-level setup uses simulated variant records. The mapper’s seeded enrichment null and the benchmark bootstrap quantify different things. Monte Carlo rank stability remains future work. [Benchmark inputs, arms, and leakage controls](skills/ranker-benchmark/SKILL.md)

## Credits and license

Built on [ClawBio](https://github.com/ClawBio/ClawBio). The current release is **v0.7.1** for the underlying ClawBio package in this checkout. See [CITATION.cff](CITATION.cff) and [LICENSE](LICENSE). The workflow is for research and education.
