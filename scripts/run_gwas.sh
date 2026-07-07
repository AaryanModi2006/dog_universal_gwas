#!/bin/bash
set -euo pipefail

# ============================================================
# run_gwas.sh  —  universal one-shot GWAS runner
#
# Reuses genotypes + kinship built by dog_mitf_gwas_project.
# Builds phenotype from ANY standard lookup, runs GEMMA, plots, reports.
#
# Usage (from the repo root):
#   bash run_gwas.sh <lookup_file_in_metadata> <trait_name>
# Example:
#   bash run_gwas.sh phenotype_lookup_earlength.tsv ear_length
#
# The lookup must live in metadata/ and have columns:
#   VCF_ID  Breed  Sex  phenotype     (phenotype: 2=case, 1=control, NA=unused)
# ============================================================

if [ "$#" -lt 2 ]; then
  echo "Usage: bash run_gwas.sh <lookup_file_in_metadata> <trait_name>"
  echo "Example: bash run_gwas.sh phenotype_lookup_earlength.tsv ear_length"
  exit 1
fi

LOOKUP_NAME="$1"     # e.g. phenotype_lookup_earlength.tsv
TRAIT="$2"           # e.g. ear_length  (used to name outputs)

PROJECT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )/.." && pwd )"
cd "$PROJECT_DIR"

LOOKUP="metadata/$LOOKUP_NAME"

# ---- shared inputs (reused, built by MITF project) ----
SHARED="/media/caronelab/6TB_drive/Dog_Genome_Project/processed_data/gemma"
GENO="$SHARED/dogs_numchr"
KINSHIP="$SHARED/dogs_kinship.cXX.txt"

# ---- this run's outputs (named by trait, kept separate) ----
OUTDIR="/media/caronelab/6TB_drive/Dog_Genome_Project/processed_data/universal_gwas/$TRAIT"
PHENO="$OUTDIR/phenotype.txt"
COVAR="$OUTDIR/covar_sex.txt"
OUT_NAME="${TRAIT}_gwas"
ASSOC="$OUTDIR/${OUT_NAME}.assoc.txt"
PLOT="$OUTDIR/${TRAIT}_manhattan.png"

mkdir -p logs "$OUTDIR"
LOG="logs/run_gwas_${TRAIT}.log"
exec > >(tee "$LOG") 2>&1

echo "==================================================="
echo "UNIVERSAL GWAS  —  trait: $TRAIT  —  $(date)"
echo "Lookup: $LOOKUP"
echo "==================================================="

# ---- Check inputs ----
echo ""; echo "### Checking inputs"
[ -f "$LOOKUP" ] || { echo "ERROR: lookup not found: $LOOKUP"; exit 1; }
for f in "$GENO.bed" "$GENO.bim" "$GENO.fam" "$KINSHIP"; do
  [ -f "$f" ] || { echo "ERROR: missing shared input: $f"; exit 1; }
done
echo "  all inputs found."

# ---- Stage 1: build phenotype ----
echo ""; echo "### STAGE 1: build phenotype"
Rscript scripts/build_phenotype.R "$LOOKUP" "$OUTDIR"
[ -f "$PHENO" ] || { echo "ERROR: phenotype not created"; exit 1; }

# ---- Stage 2: alignment check (722-row match) ----
echo ""; echo "### STAGE 2: alignment check"
NFAM=$(wc -l < "$GENO.fam"); NPHE=$(wc -l < "$PHENO"); NCOV=$(wc -l < "$COVAR")
echo "  .fam:$NFAM  pheno:$NPHE  covar:$NCOV"
[ "$NFAM" -eq "$NPHE" ] && [ "$NFAM" -eq "$NCOV" ] || { echo "ERROR: rows not aligned"; exit 1; }
echo "  OK aligned."

# ---- Stage 3: GEMMA ----
echo ""; echo "### STAGE 3: GEMMA association"
gemma -bfile "$GENO" -p "$PHENO" -c "$COVAR" -k "$KINSHIP" -lmm 1 \
      -outdir "$OUTDIR" -o "$OUT_NAME"
[ -f "$ASSOC" ] || { echo "ERROR: assoc not found"; exit 1; }
echo "  variants tested:"; wc -l < "$ASSOC"

# ---- Stage 4: plot ----
echo ""; echo "### STAGE 4: Manhattan plot"
Rscript scripts/08_plot_results.R "$ASSOC" "$PLOT"

# ---- Stage 5: top hits ----
echo ""; echo "### STAGE 5: strongest signals genome-wide"
PWCOL=$(head -1 "$ASSOC" | tr '\t' '\n' | grep -n '^p_wald$' | cut -d: -f1)
head -1 "$ASSOC"
awk 'NR>1' "$ASSOC" | sort -g -k"$PWCOL" | head -10

echo ""
echo "==================================================="
echo "DONE  —  trait: $TRAIT  —  $(date)"
echo "Results: $ASSOC"
echo "Plot:    $PLOT"
echo "==================================================="