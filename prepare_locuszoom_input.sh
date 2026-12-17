#!/bin/bash
# ============================================================
# Prepare LocusZoom input files from PLINK assoc.linear output
# For rs2071225 regional plots (Supplementary Figures 1B, 2B, 3B)
#
# Input:  PLINK .assoc.linear and .frq files (X chromosome)
# Output: Tab-separated LocusZoom input files with columns:
#         #chrom  pos  rsid  ref  alt  neg_log_pvalue  beta  stderr_beta  alt_allele_freq
#
# Note: CHR=X is coded as 23 for LocusZoom
# ============================================================

set -euo pipefail

PLINK_DIR="path/to/plink/results"
OUTDIR="locuszoom_input"
mkdir -p "$OUTDIR"

# ---- Header ----
HEADER="#chrom\tpos\trsid\tref\talt\tneg_log_pvalue\tbeta\tstderr_beta\talt_allele_freq"

# ---- Function to generate one LocusZoom file ----
make_locuszoom_file() {
    local assoc="$1"   # PLINK .assoc.linear file
    local frq="$2"     # PLINK .frq file (same set of SNPs)
    local out="$3"     # output filename

    echo -e "$HEADER" > "$out"

    # Join assoc with frq to get ref allele (A2) and MAF (MAF column)
    # assoc.linear columns: CHR SNP BP A1 TEST NMISS BETA STAT P
    # frq columns:          CHR SNP A1 A2 MAF NCHROBS
    awk 'NR==FNR && FNR>1 {
            ref[$2]=$4;   # A2 = reference allele
            maf[$2]=$5    # MAF
            next
         }
         FNR>1 && $9!="NA" && $9+0>0 {
            snp=$2
            nlp = -log($9)/log(10)
            print 23"\t"$3"\t"snp"\t"ref[snp]"\t"$4"\t"nlp"\t"$7"\t"$8"\t"maf[snp]
         }' "$frq" "$assoc" >> "$out"

    echo "Written: $out ($(wc -l < "$out") lines)"
}

# ---- Combined (both sexes) ----
echo "=== Combined XWAS ==="
make_locuszoom_file \
    "$PLINK_DIR/combined_sexfixed.assoc.linear" \
    "$PLINK_DIR/combined_sexfixed.frq" \
    "$OUTDIR/locuszoom_combined_sexfixed.txt"

# ---- Males ----
echo "=== Males XWAS ==="
make_locuszoom_file \
    "$PLINK_DIR/males_sexfixed.assoc.linear" \
    "$PLINK_DIR/males_sexfixed.frq" \
    "$OUTDIR/locuszoom_males_sexfixed.txt"

# ---- Females ----
echo "=== Females XWAS ==="
make_locuszoom_file \
    "$PLINK_DIR/females_sexfixed.assoc.linear" \
    "$PLINK_DIR/females_sexfixed.frq" \
    "$OUTDIR/locuszoom_females_sexfixed.txt"

echo ""
echo "All LocusZoom input files ready in: $OUTDIR"
echo "Upload to https://my.locuszoom.org/ and center on rs2071225"
echo "Recommended window: ±100 kb"
