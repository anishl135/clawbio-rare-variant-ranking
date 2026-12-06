#!/usr/bin/env bash
# Run a GRCh38 VCF and matching HPO input through ClawBio without overwriting a prior run.
set -euo pipefail

usage() {
  echo "Usage: bash scripts/run_vcf_case.sh <GRCh38.vcf[.gz]> <hpo.txt|csv|json> [--inheritance file.csv] [--output dir]"
}

if [[ ${1:-} == --help ]]; then usage; exit 0; fi
if (( $# < 2 )); then usage >&2; exit 2; fi
vcf=$(realpath -e -- "$1")
phenotypes=$(realpath -e -- "$2")
shift 2
inheritance=()
output=""
while (( $# )); do
  if (( $# < 2 )); then usage >&2; exit 2; fi
  case "$1" in
    --inheritance) inheritance=(--inheritance "$(realpath -e -- "$2")") ;;
    --output) output=$(realpath -m -- "$2") ;;
    *) usage >&2; exit 2 ;;
  esac
  shift 2
done

root=$(cd "$(dirname "$0")/.." && pwd)
clawbio="$root"
if [[ -d $root/ClawBio ]]; then clawbio="$root/ClawBio"; fi
data_dir=$(realpath -m -- "${CLAWBIO_REFERENCE_DATA:-$root/data}")
hpo="$data_dir/hpo"
atlas="$data_dir/hpa/rna_single_cell_type.tsv"
for reference in "$hpo/hp.obo" "$hpo/genes_to_phenotype.txt" "$hpo/phenotype.hpoa" "$hpo/genes_to_disease.txt" "$atlas"; do
  if [[ ! -r $reference ]]; then
    echo "Missing reference: $reference. Set CLAWBIO_REFERENCE_DATA to your HPO/HPA data directory." >&2
    exit 1
  fi
done
bridge_commit=516ae9b2407f91c4c7ac00acbb7f11bc6447b8bf
bridge="$clawbio/scripts/vcf_to_candidates.py"
if [[ ! -f $bridge ]]; then
  git -C "$clawbio" cat-file -e "$bridge_commit:scripts/vcf_to_candidates.py"
fi
if [[ -z $output ]]; then
  output=$(mktemp -d "${TMPDIR:-/tmp}/clawbio-vcf-case.XXXXXX")
else
  # Refuse an existing destination so reports from different runs never mix.
  mkdir -- "$output"
fi

export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$output/.matplotlib"
export UV_CACHE_DIR="$output/.uv-cache"
cd "$clawbio"
py=(uv run --offline --no-sync python)
case_id=$(basename "$vcf" .gz)
case_id=${case_id%.vcf}
echo "Run directory: $output"

"${py[@]}" skills/variant-annotation/variant_annotation.py --input "$vcf" --assembly GRCh38 \
  --output "$output/annotation" --no-cache
annotated="$output/annotation/tables/annotated_variants.tsv"
"${py[@]}" - "$annotated" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="", encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
failed = [row for row in rows if row["vep_status"] != "ok"]
if not rows or failed:
    raise SystemExit(
        f"VEP returned incomplete annotations ({len(failed)} of {len(rows)} failed). "
        "See annotation/report.md in the run directory. Ranking stopped."
    )
PY
bridge_args=(--input "$annotated" --output "$output/candidates.csv" "${inheritance[@]}")
if [[ -f $bridge ]]; then
  "${py[@]}" "$bridge" "${bridge_args[@]}"
else
  git show "$bridge_commit:scripts/vcf_to_candidates.py" | "${py[@]}" - "${bridge_args[@]}"
fi
if ! sed -n '2{p;q;}' "$output/candidates.csv" | grep -q .; then
  echo "No gene-linked candidates remain after annotation. Ranking stopped." >&2
  exit 1
fi

"${py[@]}" skills/hpo-term-reader/hpo_term_reader.py --input "$phenotypes" \
  --hpo-obo "$hpo/hp.obo" --gene-annotations "$hpo/genes_to_phenotype.txt" --output "$output/hpo"
terms="$output/hpo/tables/hpo_terms.csv"
"${py[@]}" skills/hpo-gene-phenotype-matcher/hpo_gene_phenotype_matcher.py --input "$terms" \
  --candidates "$output/candidates.csv" --hpo-snapshot "$hpo" --case-id "$case_id" --output "$output/match"
"${py[@]}" skills/hpo-celltype-mapper/hpo_celltype_mapper.py --input "$terms" --hpo-obo "$hpo/hp.obo" \
  --gene-annotations "$hpo/genes_to_phenotype.txt" --specificity-source "$atlas" --output "$output/celltypes"
"${py[@]}" skills/celltype-variant-weighter/celltype_variant_weighter.py --input "$output/candidates.csv" \
  --celltypes "$output/celltypes/tables/celltypes_per_phenotype.csv" --hpo-terms "$terms" \
  --specificity-source "$atlas" --case-id "$case_id" --output "$output/weights"
"${py[@]}" skills/rare-variant-ranker/rare_variant_ranker.py --input "$output/candidates.csv" \
  --celltype-evidence "$output/weights/tables/evidence_rows.csv" \
  --moi-consistency "$output/match/tables/moi_consistency.csv" --case-id "$case_id" --output "$output/ranked"
"${py[@]}" "$root/scripts/check_ledger.py" "$output/ranked"
(cd "$output/ranked" && sha256sum --check --quiet reproducibility/checksums.sha256)
printf '\nFinal report: %s\nRanked variants: %s\nEvidence ledger: %s\nCell types: %s\n' \
  "$output/ranked/report.html" "$output/ranked/tables/ranked_variants.csv" \
  "$output/ranked/tables/evidence_ledger.csv" "$output/celltypes/tables/celltypes_per_phenotype.csv"
