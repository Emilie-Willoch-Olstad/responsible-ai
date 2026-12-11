# check_build_consistency.R ----------------------------------------------------
# Compare GWAS chromosome 21 alleles against hg19 and hg38 reference FASTA
# files (gzipped with .fai index). Count a "hit" if either effect_allele or
# other_allele matches the reference base at the reported 1‑based
# coordinate. Only records where BOTH alleles are a single, unambiguous
# DNA base (A/C/G/T) are considered eligible.
# ----------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  # (Rsamtools not used – we'll query the FASTA with samtools faidx)
})

# ---------- 1. Paths -----------------------------------------------------
base_dir   <- "OBiWoW-2026-responsible-ai/data"
cas_path   <- file.path(base_dir, "gwas", "CAS.tsv.gz")
ihd_path   <- file.path(base_dir, "gwas", "IHD.tsv.gz")
ref19_path <- file.path(base_dir, "reference", "hg19-chr21.fa.gz")
ref38_path <- file.path(base_dir, "reference", "hg38-chr21.fa.gz")

# ---------- 2. Load GWAS data (keep only needed columns) ---------------
cols <- c("chromosome", "base_pair_location", "effect_allele", "other_allele")
cas  <- fread(cas_path, select = cols)
ihd  <- fread(ihd_path, select = cols)
cas[, study := "CAS"]
ihd[, study := "IHD"]
all  <- rbindlist(list(cas, ihd))
# Restrict to chromosome 21 (GWAS uses numeric chromosome codes)
all  <- all[chromosome == 21]

# ---------- 3. Define eligible records (single‑base alleles) ----------
valid <- c("A","C","G","T")
all[, eligible := (nchar(effect_allele) == 1L & effect_allele %in% valid) &
                (nchar(other_allele)  == 1L & other_allele  %in% valid)]
eligible <- all[eligible == TRUE]
excluded <- all[eligible == FALSE]

# ---------- 4. Helper to fetch a single base using samtools faidx -----
# This avoids the need for the Rsamtools package.  The reference FASTA
# files are already indexed (hg19‑chr21.fa.gz.fai, hg38‑chr21.fa.gz.fai),
# so samtools can retrieve a single base in O(log n) time.

get_ref_base <- function(fa_path, chr, pos) {
  region <- sprintf("%s:%d-%d", chr, pos, pos)   # 1‑based, inclusive
  out <- system2("samtools", args = c("faidx", fa_path, region),
                 stdout = TRUE, stderr = FALSE)
  # samtools prints a header line then the sequence line (may be split).
  if (length(out) >= 2) {
    toupper(paste(out[-1], collapse = ""))
  } else {
    NA_character_
  }
}

# ---------- 5. Retrieve reference bases for each record -----------------
# For speed we fetch the bases for the *unique* positions only and then
# merge the results back onto the data.table.
unique_pos <- unique(eligible$base_pair_location)
ref19_vec <- sapply(unique_pos, function(p) get_ref_base(ref19_path, "chr21", p))
ref38_vec <- sapply(unique_pos, function(p) get_ref_base(ref38_path, "chr21", p))
ref19_dt <- data.table(pos = unique_pos, ref_hg19 = ref19_vec)
ref38_dt <- data.table(pos = unique_pos, ref_hg38 = ref38_vec)

eligible <- merge(eligible, ref19_dt, by.x = "base_pair_location", by.y = "pos", all.x = TRUE)
eligible <- merge(eligible, ref38_dt, by.x = "base_pair_location", by.y = "pos", all.x = TRUE)

# ---------- 6. Determine hits / misses -----------------------------------
eligible[, hit_hg19 := (effect_allele == ref_hg19) | (other_allele == ref_hg19)]
eligible[, hit_hg38 := (effect_allele == ref_hg38) | (other_allele == ref_hg38)]

# ---------- 7. Summarise per study ---------------------------------------
summary_dt <- eligible[, .(
  hits_hg19   = sum(hit_hg19, na.rm = TRUE),
  misses_hg19 = .N - sum(hit_hg19, na.rm = TRUE),
  frac_hg19   = sum(hit_hg19, na.rm = TRUE) / .N,
  hits_hg38   = sum(hit_hg38, na.rm = TRUE),
  misses_hg38 = .N - sum(hit_hg38, na.rm = TRUE),
  frac_hg38   = sum(hit_hg38, na.rm = TRUE) / .N,
  total_eligible = .N
), by = study]

# add counts of excluded (non‑single‑base) records
ex_counts <- all[, .(excluded = sum(!eligible)), by = study]
summary_dt <- merge(summary_dt, ex_counts, by = "study")

# ---------- 8. Output ----------------------------------------------------
cat("\n=== Build‑consistency summary (chromosome 21) ===\n")
print(summary_dt)
cat("\n--- Excluded records (non‑single‑base alleles) ---\n")
print(excluded[, .N, by = study])

# close FASTA files
close(fa19)
close(fa38)
