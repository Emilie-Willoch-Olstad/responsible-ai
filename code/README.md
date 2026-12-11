# Analysis code

This directory contains the analysis code for the workshop tasks.

## Task 2 - Miami plots of GWAS summary statistics

Compares two sets of GWAS summary statistics, **CAS** (coronary atherosclerosis,
GWAS Catalog [GCST90043957](https://www.ebi.ac.uk/gwas/studies/GCST90043957))
and **IHD** (chronic ischaemic heart disease,
[GCST90473543](https://www.ebi.ac.uk/gwas/studies/GCST90473543)), in Miami
plots: CAS is drawn above the x axis and IHD below it. The plots are written
from scratch with ggplot2 (no Manhattan/Miami plotting packages).

### Layout

| File | Purpose |
|---|---|
| `R/miami_plot.R` | Reusable function library: reading/cleaning GWAS files, standardising chromosome codes, building the genomic axis, the colorspace palette and `miami_plot()` itself |
| `run_miami_original.R` | Driver script that produces the two task figures |

### Running

From the repository root:

```sh
Rscript code/run_miami_original.R
```

Optional overrides:

```sh
Rscript code/run_miami_original.R --top=<path/to/CAS.tsv.gz> \
    --bottom=<path/to/IHD.tsv.gz> --out-dir=<output/directory>
```

Outputs (written to `task2/` by default):

- `miami_original.png` - all chromosomes
- `miami_original_chr19.png` - chromosome 19 only

### Dependencies

R packages: `data.table`, `ggplot2` and `colorspace` (the palette source).
The driver installs any that are missing. If the system R library is not
writable, install them with:

```sh
sudo Rscript -e 'install.packages(c("colorspace", "R.utils"), repos = "https://cloud.r-project.org")'
```

(`R.utils` only lets `fread()` stream `.gz` files directly; without it the
code automatically falls back to a `zcat` pipe.)

### Reuse

`R/miami_plot.R` is trait-agnostic. Example for other data:

```r
source("code/R/miami_plot.R")
top <- read_gwas_sumstats("data/gwas/CAS.tsv.gz")     # columns: chromosome,
bottom <- read_gwas_sumstats("data/gwas/IHD.tsv.gz")  # base_pair_location, p_value
p <- miami_plot(top, bottom, top_name = "CAS", bottom_name = "IHD")
p19 <- miami_plot(top[chrom == 19], bottom[chrom == 19])  # single chromosome
```

Useful `miami_plot()` arguments: `significance` (threshold lines, NULL to
hide), `n_colors`/`palette` (chromosome colours, any sequential colorspace
palette), `point_size`/`point_alpha` (point density), `gap` (space between
chromosomes), and the standard `title`/`subtitle`/`caption` labels. A given
chromosome always receives the same colour across figures.
