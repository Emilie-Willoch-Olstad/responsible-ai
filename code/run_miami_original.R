#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Task 2 - Miami plots comparing CAS and IHD GWAS summary statistics.
#
# Produces two figures:
#   task2/miami_original.png          all chromosomes
#   task2/miami_original_chr19.png     chromosome 19 only
#
# Usage:
#   Rscript code/run_miami_original.R
# Optional overrides (key=value):
#   Rscript code/run_miami_original.R --top=<path/to/CAS.tsv.gz> \
#       --bottom=<path/to/IHD.tsv.gz> --out-dir=<output/directory>
#
# The plotting logic lives in code/R/miami_plot.R and is fully reusable for
# other traits, chromosome subsets or palettes.
# ------------------------------------------------------------------------------

# -- Locate the repository root and the shared function library ----------------
all_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", all_args, value = TRUE)
script_file <- if (length(file_arg) > 0L) {
  normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = FALSE)
} else {
  # e.g. when the script is sourced interactively; assume the working
  # directory is the repository root.
  file.path(getwd(), "code", "run_miami_original.R")
}
repo_root <- normalizePath(file.path(dirname(script_file), ".."),
                           mustWork = FALSE)

# -- Ensure required packages are available --------------------------------------
required_pkgs <- c("data.table", "ggplot2", "colorspace")
missing <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                 logical(1), quietly = TRUE)]
if (length(missing) > 0L) {
  message("Installing missing R package(s): ",
          paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
}
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is not available. Install it with:\n",
         "  sudo Rscript -e 'install.packages(\"", pkg,
         "\", repos = \"https://cloud.r-project.org\")'")
  }
}

source(file.path(repo_root, "code", "R", "miami_plot.R"))

# -- Command-line options ----------------------------------------------------------
opts <- list()
cli <- commandArgs(trailingOnly = TRUE)
if (length(cli) > 0L) {
  kv <- strsplit(cli, "=", fixed = TRUE)
  keys <- sub("^--", "", vapply(kv, function(p) p[1L], character(1)))
  vals <- vapply(kv,
                 function(p) if (length(p) > 1L) paste(p[-1L], collapse = "=") else NA_character_,
                 character(1))
  keep <- !is.na(vals)
  opts <- stats::setNames(as.list(vals[keep]), keys[keep])
}

# Default inputs: the workshop materials clone that lives inside this
# repository (see docs/SETUP.md); override with --top / --bottom if your
# data live elsewhere.
data_dir <- file.path(repo_root, "OBiWoW-2026-responsible-ai",
                      "data", "gwas")
top_path <- if (!is.null(opts$top)) opts$top else file.path(data_dir, "CAS.tsv.gz")
bottom_path <- if (!is.null(opts$bottom)) opts$bottom else file.path(data_dir, "IHD.tsv.gz")
out_dir <- if (!is.null(opts[["out-dir"]])) opts[["out-dir"]] else file.path(repo_root, "task2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# -- Read the summary statistics ---------------------------------------------------
message("Reading CAS: ", top_path)
cas <- read_gwas_sumstats(top_path)
message("Reading IHD: ", bottom_path)
ihd <- read_gwas_sumstats(bottom_path)

fmt_n <- function(n) format(n, big.mark = ",", trim = TRUE)
provenance <- paste(
  "Data: NHGRI-EBI GWAS Catalog (CC0),",
  "CAS = GCST90043957, IHD = GCST90473543;",
  "files are pre-filtered to p < 0.05 (CAS) and p < 0.01 (IHD)."
)
palette_note <- paste("Chromosome colours are cycled from the colorspace",
                      "'BurgYl' palette.")

# -- Figure 1: all chromosomes ------------------------------------------------------
p_all <- miami_plot(
  top = cas, bottom = ihd,
  top_name = "CAS", bottom_name = "IHD",
  title = "Miami plot of GWAS summary statistics: CAS vs IHD",
  subtitle = paste("Coronary atherosclerosis (CAS, top track) vs chronic",
                  "ischaemic heart disease (IHD, bottom track);",
                  "both tracks share the same -log10(p) scale"),
  caption = paste0(
    "Top: CAS, n = ", fmt_n(nrow(cas)), " variants. ",
    "Bottom: IHD, n = ", fmt_n(nrow(ihd)), " variants. ",
    "Dashed lines mark the genome-wide significance threshold (p = 5e-8). ",
    palette_note, " ", provenance
  )
)
out_all <- file.path(out_dir, "miami_original.png")
message("Writing figure: ", out_all)
ggplot2::ggsave(out_all, p_all, width = 14, height = 8.5,
                units = "in", dpi = 300, bg = "white")

# -- Figure 2: chromosome 19 only ----------------------------------------------------
chr <- 19L
cas19 <- cas[chrom == chr]
ihd19 <- ihd[chrom == chr]
p_chr19 <- miami_plot(
  top = cas19, bottom = ihd19,
  top_name = "CAS", bottom_name = "IHD",
  point_size = 0.6, point_alpha = 0.65,
  title = "Miami plot of GWAS summary statistics: chromosome 19",
  subtitle = paste("Coronary atherosclerosis (CAS, top track) vs chronic",
                  "ischaemic heart disease (IHD, bottom track);",
                  "both tracks share the same -log10(p) scale"),
  caption = paste0(
    "Top: CAS, n = ", fmt_n(nrow(cas19)), " variants on chromosome 19. ",
    "Bottom: IHD, n = ", fmt_n(nrow(ihd19)), " variants on chromosome 19. ",
    "Dashed lines mark the genome-wide significance threshold (p = 5e-8). ",
    palette_note, " ", provenance
  )
)
out_chr19 <- file.path(out_dir, "miami_original_chr19.png")
message("Writing figure: ", out_chr19)
ggplot2::ggsave(out_chr19, p_chr19, width = 10, height = 8.5,
                units = "in", dpi = 300, bg = "white")

# -- Summary -----------------------------------------------------------------------
message("\nDone.")
message("  CAS: ", fmt_n(nrow(cas)), " variants (", fmt_n(nrow(cas19)),
        " on chromosome 19)")
message("  IHD: ", fmt_n(nrow(ihd)), " variants (", fmt_n(nrow(ihd19)),
        " on chromosome 19)")
for (f in c(out_all, out_chr19)) {
  message(sprintf("  %s (%.1f MB)", f, file.size(f) / 1024^2))
}
