#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Generate Miami plots using the GRCh38‑lifted CAS data (task3/CAS_GRCh38.tsv.gz)
# and the original IHD data (hg19). The output figures are written to the
# repository root under ``task3/miami_grch38.png`` and ``task3/miami_grch38_chr19.png``.
# ------------------------------------------------------------------------------

required_pkgs <- c("data.table", "ggplot2", "colorspace")
missing <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                 logical(1), quietly = TRUE)]
if (length(missing) > 0L) {
  message("Installing missing R package(s): ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
}
invisible(lapply(required_pkgs, requireNamespace, quietly = TRUE))

# Locate repository root (same logic as the original script)
all_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", all_args, value = TRUE)
script_file <- if (length(file_arg) > 0L) {
  normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = FALSE)
} else {
  file.path(getwd(), "code", "run_miami_grch38.R")
}
repo_root <- normalizePath(file.path(dirname(script_file), ".."), mustWork = FALSE)

# Load the generic Miami‑plot functions
source(file.path(repo_root, "code", "R", "miami_plot.R"))

# ------------------------------------------------------------------------------
# Input file locations
cas_path <- file.path(repo_root, "task3", "CAS_GRCh38.tsv.gz")
ihd_path <- file.path(repo_root, "OBiWoW-2026-responsible-ai", "data", "gwas", "IHD.tsv.gz")

# ------------------------------------------------------------------------------
# Read CAS (GRCh38) – we need to drop non‑standard contigs that contain an underscore
cas_raw <- data.table::fread(cas_path,
                             select = c("chromosome", "base_pair_location", "p_value"))
# Keep only primary chromosomes (numeric or X/Y/MT). The liftOver conversion kept
# the original numeric code for main chromosomes, but alternative loci have an
# underscore in the name (e.g., "2_KI270894v1_alt").
cas_raw <- cas_raw[!grepl("_", chromosome)]
# Cast chromosome to character for the helper
cas_raw[, chromosome := as.character(chromosome)]
# Standardise & add log10p (mirroring read_gwas_sumstats behaviour)
cas_raw[, chrom := standardise_chromosome(chromosome)]
cas_raw[, chr_label := format_chromosome(chrom)]
cas_raw[, log10p := -log10(p_value)]
cas_raw <- cas_raw[order(chrom, base_pair_location)]
data.table::setcolorder(cas_raw, c("chrom", "chr_label", "base_pair_location", "p_value", "log10p"))

# ------------------------------------------------------------------------------
# Read IHD using the existing helper (it already handles hg19 correctly)
ihd <- read_gwas_sumstats(ihd_path)

# ------------------------------------------------------------------------------
# Plot all chromosomes
p_all <- miami_plot(
  top = cas_raw,
  bottom = ihd,
  top_name = "CAS (GRCh38)",
  bottom_name = "IHD (hg19)",
  title = "Miami plot: CAS (GRCh38) vs IHD (hg19)",
  subtitle = "All chromosomes",
  caption = "CAS data lifted to GRCh38; non‑standard contigs omitted"
)
out_all <- file.path(repo_root, "task3", "miami_grch38.png")
ggplot2::ggsave(out_all, p_all, width = 14, height = 8.5, units = "in", dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# Plot chromosome 19 only
chr19 <- 19L
cas19 <- cas_raw[chrom == chr19]
ihd19 <- ihd[chrom == chr19]
p_chr19 <- miami_plot(
  top = cas19,
  bottom = ihd19,
  top_name = "CAS (GRCh38)",
  bottom_name = "IHD (hg19)",
  title = "Miami plot: CAS (GRCh38) vs IHD (hg19) – chromosome 19",
  subtitle = NULL,
  point_size = 0.6,
  point_alpha = 0.65,
  caption = "CAS data lifted to GRCh38; non‑standard contigs omitted"
)
out_chr19 <- file.path(repo_root, "task3", "miami_grch38_chr19.png")
ggplot2::ggsave(out_chr19, p_chr19, width = 10, height = 8.5, units = "in", dpi = 300, bg = "white")

message("Figures written to ", out_all, " and ", out_chr19)
