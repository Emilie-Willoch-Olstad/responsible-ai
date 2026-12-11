# Specification for the GRCh38 CAS – IHD Miami Plot Analysis

This document describes the **minimum requirements** for reproducing the
complete analysis that generates Miami plots comparing the coronary atherosclerosis
(`CAS`) GWAS summary statistics (originally in **GRCh37 / hg19**) against the
ischemic heart disease (`IHD`) GWAS summary statistics (**GRCh37 / hg19**).

The specification is intended for an independent coding agent that will re‑
implement the workflow **from scratch**.  Only the final required inputs,
transformations, and expected outputs are listed – implementation details
such as the exact R or Python code are omitted.

---

## 1. Input data (read‑only)

| File | Description | Genome assembly |
|------|-------------|-----------------|
| `OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz` | GWAS summary statistics for coronary atherosclerosis. Columns include at least `chromosome`, `base_pair_location` (1‑based), and `p_value`. | **GRCh37 / hg19** |
| `OBiWoW-2026-responsible-ai/data/gwas/IHD.tsv.gz` | GWAS summary statistics for chronic ischaemic heart disease. Same minimal columns as above. | **GRCh37 / hg19** |
| `OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz` | UCSC liftOver chain file that maps coordinates from hg19 → hg38. | — |

All files are read‑only and must not be altered by the analysis.

---

## 2. Coordinate conversion (CAS → GRCh38)

1. **Convert** the `CAS.tsv.gz` records from hg19 to hg38 using the UCSC
   `liftOver` tool and the provided chain file.
2. The conversion must be performed on **single‑base intervals**:
   `BED` start = `base_pair_location - 1`, `BED` end = `base_pair_location`.
3. **Output** two files in the repository root under `task3/`:
   * `task3/CAS_GRCh38.tsv.gz` – a **gzipped TSV** that retains all original GWAS
     columns, but with the `chromosome` and `base_pair_location` columns replaced
     by the lifted‑over values (converted back to 1‑based coordinates).
   * `task3/CAS_unmapped.bed` – a **BED** file containing every record that could
     not be mapped. The BED must keep the original chromosome name, start, end,
     and a fourth column with a unique row identifier.
4. **Filtering**: any lifted‑over record whose chromosome name contains an
   underscore (e.g., `2_KI270894v1_alt`) is considered a non‑primary contig and
   must be excluded from `CAS_GRCh38.tsv.gz`. Those records can be dropped or
   written to the unmapped BED.
5. **Reporting**: after conversion the script should print the number of mapped
   and unmapped records.

### Limitations of the conversion step
* `liftOver` guarantees only that the start coordinate is mapped; complex
  rearrangements or multi‑segment mappings are reduced to the first block.
* Alternative haplotype or decoy contigs are omitted (see filtering rule).
* A small fraction of input loci may be dropped because they fall in gaps or
  map to regions not present in the target assembly.

---

## 3. Miami plot generation (GRCh38 CAS vs hg19 IHD)

Two Manhattan‑style Miami plots must be created using the **converted CAS** data
and the **original IHD** data.

### 3.1 Required behaviour
* The plotting routine must read the two GWAS tables, standardise chromosome
  identifiers to the canonical numeric order (1‑22, X = 23, Y = 24, MT = 25),
  and compute `-log10(p_value)` for each variant.
* The **upper track** shows the CAS (GRCh38) points (positive Y values). The
  **lower track** shows the IHD (hg19) points (negative Y values).
* Both tracks share a single genomic X axis that concatenates chromosomes in
  order, optionally inserting a small gap between them.
* A dashed horizontal line at the genome‑wide significance threshold
  `p = 5e-8` (i.e., `-log10(p) ≈ 7.3`) must be drawn on both tracks.
* Chromosome colours should be cycled from a sequential palette (e.g. the
  `BurgYl` palette from the `colorspace` R package) – the exact colours are not
  mandated as long as the colour sequence is deterministic.

### 3.2 Output files
| Plot | Description | File path |
|------|-------------|-----------|
| **All chromosomes** | Miami plot covering chromosomes 1‑22, X, Y, MT. | `task3/miami_grch38.png` |
| **Chromosome 19 only** | Same plot but restricted to chromosome 19. | `task3/miami_grch38_chr19.png` |

Both figures must be PNG images, at least 300 dpi, and sized similarly to the
original workshop figures (≈ 14 in × 8.5 in for the full‑genome plot).

### 3.3 Limitations of the plotting step
* Non‑primary contigs (names containing “_”) are omitted from the CAS dataset;
  consequently they will not appear in the plots.
* The IHD data is used as‑is (hg19 coordinates). No liftOver is performed for IHD.
* The analysis assumes that the input files contain **valid** numeric `p_value`
  entries; values ≤ 0 are clamped to the smallest positive double before the
  log transformation.

---

## 4. Expected repository layout after running the analysis

```
task3/
├─ CAS_GRCh38.tsv.gz        # lifted‑over CAS summary statistics (GRCh38)
├─ CAS_unmapped.bed        # BED of records that failed liftOver
├─ miami_grch38.png        # Miami plot – all chromosomes
└─ miami_grch38_chr19.png  # Miami plot – chromosome 19 only
```

All generated files are **derived data** and should be ignored by version
control (the repository `.gitignore` must contain entries for these four paths).

---

## 5. Tool and environment requirements

* **UCSC `liftOver` binary** (available on the PATH).
* **R (≥ 4.0)** with the packages `data.table`, `ggplot2`, and `colorspace`.
* **Python 3** is *not* required for the final analysis; any helper scripts can be
  written in either language as long as the behaviour above is reproduced.

---

## 6. Acceptance criteria for a re‑implementation

1. Running the conversion step on the supplied inputs produces `CAS_GRCh38.tsv.gz`
   and `CAS_unmapped.bed` with the **same record counts** (≈ 789 357 mapped, ≈ 372
   unmapped in the reference run).
2. The two Miami‑plot PNG files are created at the paths listed in §4 and are
   visually comparable (same axis layout, significance line, chromosome colour
   ordering) to the reference figures.
3. All four output files are listed in `.gitignore` so they are not tracked.
4. The script(s) exit with a zero status code when successful and provide a
   concise console summary of mapped/unmapped counts and the locations of the
   generated figures.

---

**End of specification**
