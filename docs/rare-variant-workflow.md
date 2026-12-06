# Run the rare-variant workflow

Install the variant annotation dependency with `uv sync --extra region-fetch`. Supply a GRCh38 VCF and its matching HPO input. The annotator sends the variant coordinates and alleles to Ensembl VEP. HPO terms and optional inheritance evidence are processed locally.

Set `CLAWBIO_REFERENCE_DATA` to a directory containing `hpo/hp.obo`, `hpo/genes_to_phenotype.txt`, `hpo/phenotype.hpoa`, `hpo/genes_to_disease.txt`, and `hpa/rna_single_cell_type.tsv`. The default is `data/` in the checkout. Obtain those reference files separately.

```bash
CLAWBIO_REFERENCE_DATA=/path/to/reference-data \
  bash scripts/run_vcf_case.sh case.grch38.vcf case.hpo.txt
```

Add `--inheritance case.inheritance.csv` to supply published or independently verified `variant_id,inheritance` rows. Add `--output new_directory` to keep the run at a specific location. Otherwise the runner creates a fresh temporary output directory. See [the candidate contract](data_contracts.md) for bridge columns.

The runner checks annotation completeness and the ranking ledger. It prints the ranked HTML report path, the ranked CSV, the ledger, and the phenotype-to-cell-type table. Scores are experimental prioritization points. An indexed BAM or CRAM and the matching reference are required for separate read-level inspection in IGV.
