# Data contracts — rare-variant pipeline

The candidate-variant CSV is the contract between the VCF annotation step and the
downstream evidence skills. This document is the source of truth for that schema.

## Canonical candidate schema

One row per variant, one ALT per row, unique `variant_id`. The first seven columns
are required by `rare-variant-ranker`; the rest are optional evidence.

| Column | Required | Source / meaning |
|---|---|---|
| `variant_id` | yes | Stable unique ID for this ALT. Use the VCF ID when it is present and unique; otherwise construct `chrom:pos:ref>alt`. |
| `chrom` | yes | Chromosome. |
| `pos` | yes | 1-based position. |
| `ref` | yes | Reference allele. |
| `alt` | yes | Single ALT allele. Multi-allelic sites must be split upstream. |
| `gene_symbol` | yes | HGNC symbol. Intergenic rows have no gene and cannot enter the gene-level evidence skills. |
| `consequence` | yes | Most severe VEP consequence for this transcript/gene. |
| `gene_id` | optional | Ensembl gene ID; the weighter/matcher prefer it over a stale symbol. |
| `gnomad_af` | optional | gnomAD allele frequency. The ranker's R block uses it; absent AC/AN means it cannot award the "absent from gnomAD" points. |
| `gnomad_ac`, `gnomad_an`, `gnomad_version` | optional | Needed for the absent-from-gnomAD rule and the version-specific LOEUF threshold. |
| `loftee` | optional | `HC`/`LC` from LOFTEE. Without it a LoF gets the conservative "no LOFTEE" points. |
| `alphamissense`, `spliceai_max` | optional | Block-C missense/splice evidence. Without them missense block C is `MISSING`. |
| `loeuf`, `mis_z` | optional | Gene constraint for block G. Without them block G is `MISSING`. |
| `inheritance` | optional | `de_novo`, `biallelic_hom`, `compound_het`, `hemizygous`, `inherited_het` or `unknown`. Must come from trio/pedigree data, never inferred from a solo VCF. |
| `clinvar` | optional | Display only; never scored. |

Missing optional evidence is represented by an empty value (or `unknown` for
inheritance). The ranker marks it `MISSING`; it is never treated as negative.

## Producer: `variant-annotation`

`variant-annotation` writes `tables/annotated_variants.tsv` with, among others:

```
input_id, chrom, pos, ref, alt, genotype, gene, gene_id, consequence,
clinvar_significance, gnomad_af, global_af, max_af, priority_score, ...
```

It does **not** emit the ranker's schema directly: `input_id` is the VCF ID (which
may be `.` or non-unique), the gene column is `gene`, ClinVar is
`clinvar_significance`, and the evidence columns `gnomad_ac/an/version`, `loftee`,
`alphamissense`, `spliceai_max`, `loeuf`, `mis_z` and `inheritance` are absent.
The annotator demo also requires the `pysam` extra:

```bash
uv sync --extra region-fetch
uv run python clawbio.py run variant-annotation --demo --output /tmp/variant_annotation
```

## Bridge: `scripts/vcf_to_candidates.py`

```bash
uv run python scripts/vcf_to_candidates.py \
  --input /tmp/variant_annotation/tables/annotated_variants.tsv \
  --output candidates.csv \
  [--inheritance trio_inheritance.tsv]
```

It:

1. keeps one row per `(chrom, pos, ref, alt)`, choosing the most severe
   consequence (`consequence_severity_rank`, then `priority_score`);
2. uses `input_id` as `variant_id` when it is present, not `.`, and unique;
   otherwise constructs `chrom:pos:ref>alt`;
3. renames `gene` → `gene_symbol` and `clinvar_significance` → `clinvar`;
4. carries `gnomad_af` and any optional evidence columns the annotation provides;
5. joins `--inheritance` (`variant_id,inheritance`) when supplied, otherwise writes
   `unknown`;
6. skips rows without a gene symbol (reported in the summary) because the
   downstream evidence skills are gene-level;
7. rejects multi-allelic ALT values with a clear error (split the VCF first).

The output has the canonical columns plus blanks for evidence the annotation did
not provide, so the ranker's evidence ledger is explicit about what was missing.

## Consumers

- `celltype-variant-weighter` — joins on `gene_id`/`gene_symbol`, reads `variant_id`.
- `hpo-gene-phenotype-matcher` — joins on `gene_id`/`gene_symbol`, reads `variant_id`
  and `inheritance`.
- `rare-variant-ranker` — requires the seven fields in the table above and scores the
  optional evidence; missing blocks are `MISSING`, not negative.
- `ranker-benchmark` — uses synthetic candidate records by design (identical
  variant-level evidence for causal and decoy genes); it is not a test of this
  annotation contract.

`rare-high-impact-variants` is a burden/count report, and
`clinical-variant-prioritizer` is an rsID/genotype screening API; neither is a
candidate-CSV producer.
