#!/usr/bin/env bash
# run_promoter_analysis.sh — run promoter variant detection across all strains
#
# Run from inside ~/N_gonorrhoeae-diagnostic-pipeline/
# Requires: extract_promoter_refs.py and detect_promoter_variants.py in bin/

set -euo pipefail

REFERENCE=~/n_gonorrhoeae_project/reference/FA1909_reference.fna
PROTEINS=~/n_gonorrhoeae_project/reference/genes/
PROMOTER_REFS=~/n_gonorrhoeae_project/reference/promoters/
GENOMES=~/n_gonorrhoeae_project/genomes/
RESULTS=~/n_gonorrhoeae_project/results/promoter/
THREADS=8

echo "=== Step 1: Extract reference promoter sequences from FA1909 ==="
mkdir -p "$PROMOTER_REFS"
python bin/extract_promoter_refs.py \
    --reference "$REFERENCE" \
    --proteins  "$PROTEINS" \
    --out       "$PROMOTER_REFS"

echo ""
echo "=== Step 2: Detect variants in each assembly (parallel, ${THREADS} jobs) ==="
mkdir -p "$RESULTS"

run_one() {
    local fna="$1"
    local id
    id=$(basename "$fna" .fna)
    python bin/detect_promoter_variants.py \
        --assembly  "$fna" \
        --promoters "$PROMOTER_REFS" \
        --out       "${RESULTS}/${id}_promoter.tsv"
}
export -f run_one
export PROMOTER_REFS RESULTS

find "$GENOMES" -name "*.fna" | \
    xargs -P "$THREADS" -I{} bash -c 'run_one "$@"' _ {}

echo ""
echo "=== Step 3: Merge all results into one summary TSV ==="
SUMMARY="${RESULTS}/promoter_summary.tsv"
head -1 "$(find "$RESULTS" -name "*_promoter.tsv" | head -1)" > "$SUMMARY"
find "$RESULTS" -name "*_promoter.tsv" -exec tail -n +2 {} \; >> "$SUMMARY"

echo "Done. Summary: $SUMMARY"
echo "Strains processed: $(tail -n +2 "$SUMMARY" | cut -f1 | sort -u | wc -l)"
echo "mtrR IR deletions: $(grep -c 'mtrR_promoter_13bp_IR_deletion' "$SUMMARY" || true)"
