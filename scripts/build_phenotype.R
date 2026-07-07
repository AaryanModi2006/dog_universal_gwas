#!/usr/bin/env Rscript
# build_phenotype.R  —  universal phenotype builder
# Turns ANY standard lookup into GEMMA phenotype + sex covariate, aligned to .fam order.
#
# Usage:  Rscript build_phenotype.R <lookup.tsv> <outdir>
# Lookup MUST have columns: VCF_ID, Breed, Sex, phenotype   (phenotype coded 2=case,1=control,NA)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: build_phenotype.R <lookup.tsv> <outdir>")
LOOKUP <- args[1]
OUTDIR <- args[2]

SHARED <- "/media/caronelab/6TB_drive/Dog_Genome_Project/processed_data/gemma"
FAM    <- file.path(SHARED, "dogs_numchr.fam")

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

cat("### Reading .fam:", FAM, "\n")
fam <- read.table(FAM, header = FALSE, stringsAsFactors = FALSE)
colnames(fam)[1:2] <- c("FID","IID")
cat("    dogs in .fam:", nrow(fam), "\n")

cat("### Reading lookup:", LOOKUP, "\n")
lk <- read.table(LOOKUP, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                 na.strings = "NA", quote = "", comment.char = "")
lk[] <- lapply(lk, function(col) if (is.character(col)) trimws(gsub("\r","",col)) else col)

# confirm required columns exist
for (needed in c("VCF_ID","Sex","phenotype")) {
  if (!(needed %in% colnames(lk))) stop(paste0("Lookup missing required column: ", needed))
}

# match .fam dogs to lookup BY ID
idx <- match(fam$IID, lk$VCF_ID)
if (any(is.na(idx))) {
  cat(">>> WARNING:", sum(is.na(idx)), ".fam IDs not found in lookup. First few:\n")
  print(head(fam$IID[is.na(idx)], 10))
  stop("Unmatched IDs — stopping.")
}
cat("### ID match: all", nrow(fam), "dogs matched.\n")
lk_ord <- lk[idx, ]

# recode 2=case,1=control,NA  ->  GEMMA 1=case,0=control,NA
raw    <- suppressWarnings(as.numeric(lk_ord$phenotype))
pheno  <- ifelse(is.na(raw), NA, ifelse(raw==2, 1, ifelse(raw==1, 0, NA)))
sexnum <- ifelse(lk_ord$Sex=="M", 1, ifelse(lk_ord$Sex=="F", 0, NA))

write.table(ifelse(is.na(pheno),"NA",pheno), file.path(OUTDIR,"phenotype.txt"),
            row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(data.frame(intercept=1, sex=sexnum), file.path(OUTDIR,"covar_sex.txt"),
            row.names=FALSE, col.names=FALSE, quote=FALSE)

cat("\n### VALIDATION\n")
cat("cases:", sum(pheno==1, na.rm=TRUE),
    " controls:", sum(pheno==0, na.rm=TRUE),
    " excluded(NA):", sum(is.na(pheno)), "\n")
cat("Files written to:", OUTDIR, "\n")
cat("### DONE\n")