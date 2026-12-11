# miami_plot.R ------------------------------------------------------------------
# Reusable functions for Miami plots built from GWAS summary statistics with
# ggplot2.
#
# A Miami plot stacks two half-Manhattan plots back to back on a shared
# genomic x axis:
#   * the upper track shows one trait above the x axis (positive -log10 p),
#   * the lower track shows a second trait below the x axis (negative
#     -log10 p),
#   * both directions use the same -log10(p) magnitude, so that the strength
#     of association can be compared visually between the two traits.
#
# Dependencies (all available in the workshop Codespace; see code/README.md):
#   data.table  - fast reading of (gzipped) tabular summary statistics
#   ggplot2     - plotting
#   colorspace  - the "BurgYl" palette used for chromosome colours
#
# Main entry points
#   read_gwas_sumstats()  - read and clean one summary-statistics file
#   miami_plot()          - build the Miami plot (returns a ggplot object)
# Helpers (also useful on their own)
#   standardise_chromosome(), format_chromosome(), genome_axis(),
#   miami_palette()
# ------------------------------------------------------------------------------


# -- Chromosome handling --------------------------------------------------------

#' Map raw chromosome codes onto a genome-ordered integer key
#'
#' GWAS files encode chromosomes in many ways (numbers, "X"/"Y", "chr1",
#' "M(T)", ...). This helper maps all of them onto an integer key that sorts
#' in genome order: autosomes 1-22, X = 23, Y = 24, MT = 25. Any other value
#' raises an error.
#'
#' @param x Chromosome codes (numeric or character vector).
#' @return Integer vector of chromosome keys.
standardise_chromosome <- function(x) {
  if (is.numeric(x)) {
    key <- as.integer(x)
  } else {
    s <- toupper(trimws(as.character(x)))
    s <- sub("^CHR", "", s)
    key <- suppressWarnings(as.integer(s))
    special <- c(X = 23L, Y = 24L, M = 25L, MT = 25L)
    hit <- match(s, names(special))
    key[!is.na(hit)] <- special[hit[!is.na(hit)]]
  }
  if (anyNA(key)) {
    stop("Could not interpret chromosome code(s): ",
         paste(unique(x[is.na(key)]), collapse = ", "))
  }
  out_of_range <- key < 1L | key > 25L
  if (any(out_of_range)) {
    stop("Chromosome code(s) outside 1-22, X(23), Y(24), MT(25): ",
         paste(unique(x[out_of_range]), collapse = ", "))
  }
  key
}

#' Convert a standardised chromosome key into a display label
#'
#' @param key Integer chromosome key from [standardise_chromosome()].
#' @return Character vector of labels, e.g. "1", ..., "22", "X", "Y", "MT".
format_chromosome <- function(key) {
  special <- c("23" = "X", "24" = "Y", "25" = "MT")
  out <- as.character(key)
  hit <- out %in% names(special)
  out[hit] <- special[out[hit]]
  out
}


# -- Reading summary statistics -------------------------------------------------

#' Read a GWAS summary-statistics file and prepare it for plotting
#'
#' Reads a (possibly gzipped) tab-separated file, keeps the three columns a
#' Miami plot needs (chromosome, base_pair_location, p_value), and adds:
#'   chrom      - standardised integer chromosome key (X = 23, Y = 24, MT = 25)
#'   chr_label  - display label ("1"..."22", "X", "Y", "MT")
#'   log10p     - -log10(p_value)
#'
#' Rows with missing values in any of the three columns are dropped (with a
#' message); p-values <= 0, for which -log10 is undefined, are clamped to
#' .Machine$double.xmin (with a warning).
#'
#' @param path Path to a (gzipped) tab-separated summary-statistics file.
#' @param required Column names to read and require.
#' @return A data.table with columns chrom, chr_label, base_pair_location,
#'   p_value, log10p (sorted by chrom and position).
read_gwas_sumstats <- function(path,
                               required = c("chromosome",
                                            "base_pair_location",
                                            "p_value")) {
  if (!is.character(path) || length(path) != 1L) {
    stop("`path` must be a single file path")
  }
  if (!file.exists(path)) {
    stop("GWAS summary-statistics file not found: ", path)
  }

  dt <- tryCatch(
    data.table::fread(path, select = required),
    error = function(e) {
      # fread() needs the R.utils package to stream .gz files directly.
      # If it is unavailable, fall back to a shell pipe.
      data.table::fread(cmd = paste("zcat", shQuote(path)), select = required)
    }
  )
  data.table::setDT(dt)

  n_all <- nrow(dt)
  dt <- dt[!is.na(chromosome) &
           !is.na(base_pair_location) &
           !is.na(p_value)]
  if (nrow(dt) < n_all) {
    message(basename(path), ": dropped ", n_all - nrow(dt),
            " row(s) with missing chromosome/position/p-value")
  }

  n_zero <- sum(dt$p_value <= 0)
  if (n_zero > 0L) {
    warning(basename(path), ": ", n_zero,
            " p-value(s) <= 0 clamped to .Machine$double.xmin", call. = FALSE)
    dt[p_value <= 0, p_value := .Machine$double.xmin]
  }

  dt[, chrom := standardise_chromosome(chromosome)]
  dt[, chr_label := format_chromosome(chrom)]
  dt[, log10p := -log10(p_value)]
  data.table::setorder(dt, chrom, base_pair_location)
  data.table::setcolorder(
    dt, c("chrom", "chr_label", "base_pair_location", "p_value", "log10p")
  )
  dt
}


# -- Genomic axis ----------------------------------------------------------------

#' Compute a common genomic x axis for two tracks of summary statistics
#'
#' Chromosomes are laid out left to right in genome order. Each chromosome
#' starts where the previous one ends (plus `gap` base pairs of space), so
#' positions from both tracks share one coordinate system.
#'
#' @param top,bottom Data prepared with [read_gwas_sumstats()] (or any
#'   data frame with the columns chrom, chr_label, base_pair_location).
#' @param gap Extra space between chromosomes, in base pairs.
#' @return A data.table with one row per chromosome: chrom, chr_label,
#'   length, offset (start position on the plot axis), x_start, x_center,
#'   x_end.
genome_axis <- function(top, bottom, gap = 0) {
  top <- data.table::as.data.table(top)
  bottom <- data.table::as.data.table(bottom)
  need <- c("chrom", "chr_label", "base_pair_location")
  if (!all(need %in% names(top))) {
    stop("genome_axis(): `top` is missing column(s): ",
         paste(setdiff(need, names(top)), collapse = ", "))
  }
  if (!all(need %in% names(bottom))) {
    stop("genome_axis(): `bottom` is missing column(s): ",
         paste(setdiff(need, names(bottom)), collapse = ", "))
  }

  # Widest position per chromosome across both tracks.
  lengths <- data.table::rbindlist(list(
    top[, .(chrom, base_pair_location)],
    bottom[, .(chrom, base_pair_location)]
  ))[, .(length = max(base_pair_location)), by = chrom]

  labels <- unique(data.table::rbindlist(list(
    top[, .(chrom, chr_label)],
    bottom[, .(chrom, chr_label)]
  )))
  data.table::setorderv(labels, "chrom")

  axis <- labels[lengths, on = "chrom"]  # chrom, chr_label, length
  axis[, offset := cumsum(as.numeric(length) + gap) -
                         (as.numeric(length) + gap)]
  axis[, x_start  := offset]
  axis[, x_end    := offset + as.numeric(length)]
  axis[, x_center := offset + as.numeric(length) / 2]
  axis
}


# -- Colour palette ---------------------------------------------------------------

#' Cycle-friendly colours from a colorspace palette (default: BurgYl)
#'
#' Draws `n_colors` evenly spaced colours from the darker 75% of a sequential
#' colorspace palette. The palest end of a sequential scale is avoided
#' because light colours are hard to see against a white background.
#'
#' @param n_colors Number of colours to cycle across chromosomes.
#' @param palette Name of a sequential colorspace palette.
#' @return A character vector of hex colour codes.
miami_palette <- function(n_colors = 4L, palette = "BurgYl") {
  if (n_colors < 1L) stop("`n_colors` must be >= 1")
  n <- max(2L * n_colors + 1L, 5L)
  full <- colorspace::sequential_hcl(n, palette = palette)
  idx <- round(seq(1, floor(0.75 * n) + 1, length.out = n_colors))
  unique(full[idx])
}


# -- The Miami plot ----------------------------------------------------------------

#' Build a Miami plot from two sets of GWAS summary statistics
#'
#' `top` is drawn above the x axis and `bottom` below it. Both tracks share
#' one genomic x axis and one -log10(p) magnitude, and are labelled in the
#' panel with `top_name` / `bottom_name`. Points are coloured by chromosome
#' with colours cycled from a colorspace palette (default "BurgYl"), and a
#' genome-wide significance line is drawn on both tracks by default.
#'
#' @param top,bottom Data prepared with [read_gwas_sumstats()] (or any data
#'   frame with the columns chrom, chr_label, base_pair_location, log10p).
#'   Restricting both to a subset of chromosomes zooms the plot, e.g. to one
#'   chromosome.
#' @param top_name,bottom_name Trait names shown inside the panel.
#' @param n_colors,palette Colour scheme for chromosomes; see
#'   [miami_palette()].
#' @param significance p-value for the dashed significance lines on both
#'   tracks; NULL hides the lines.
#' @param point_size,point_alpha Point geometry (smaller values suit
#'   genome-wide densities).
#' @param band_odd_chromosomes Shade odd-numbered chromosomes lightly.
#' @param gap Space between chromosomes, in base pairs.
#' @param base_size Base font size passed to the theme.
#' @param title,subtitle,caption,x_title,y_title Plot labels. When the data
#'   cover a single chromosome, x_title defaults to its Mb position label.
#'
#' @return A ggplot object.
miami_plot <- function(top,
                       bottom,
                       top_name = "Top",
                       bottom_name = "Bottom",
                       n_colors = 4L,
                       palette = "BurgYl",
                       significance = 5e-8,
                       point_size = 0.4,
                       point_alpha = 0.6,
                       band_odd_chromosomes = TRUE,
                       gap = 0,
                       base_size = 11,
                       title = NULL,
                       subtitle = NULL,
                       caption = NULL,
                       x_title = NULL,
                       y_title = "-log10(p)") {
  top <- data.table::as.data.table(top)
  bottom <- data.table::as.data.table(bottom)
  need <- c("chrom", "chr_label", "base_pair_location", "log10p")
  for (nm in need) {
    if (!nm %in% names(top)) {
      stop("`top` is missing column '", nm,
           "'. Prepare the data with read_gwas_sumstats().")
    }
    if (!nm %in% names(bottom)) {
      stop("`bottom` is missing column '", nm,
           "'. Prepare the data with read_gwas_sumstats().")
    }
  }
  if (nrow(top) == 0L || nrow(bottom) == 0L) {
    stop("`top` and `bottom` must contain at least one row each")
  }

  # -- Shared genomic x axis -----------------------------------------------------
  axis <- genome_axis(top, bottom, gap = gap)
  single <- nrow(axis) == 1L

  if (single) {
    # One chromosome: plot raw positions in megabases.
    x_top <- top$base_pair_location / 1e6
    x_bottom <- bottom$base_pair_location / 1e6
    for (col in c("x_start", "x_center", "x_end")) {
      axis[, (col) := get(col) / 1e6]
    }
    if (is.null(x_title)) {
      x_title <- sprintf("Chromosome %s position (Mb)", axis$chr_label)
    }
  } else {
    x_top <- axis$offset[match(top$chrom, axis$chrom)] +
      top$base_pair_location
    x_bottom <- axis$offset[match(bottom$chrom, axis$chrom)] +
      bottom$base_pair_location
  }

  # -- One data frame of points, signed by track ---------------------------------
  points <- data.table::rbindlist(list(
    data.table::data.table(x = x_top, y = top$log10p,
                           chr_label = top$chr_label,
                           track = "CAS",
                           chrom = top$chrom),
    data.table::data.table(x = x_bottom, y = -bottom$log10p,
                           chr_label = bottom$chr_label,
                           track = "IHD",
                           chrom = bottom$chrom)
  ))
  points[, chr_label := factor(chr_label, levels = axis$chr_label)]
  bad <- !is.finite(points$x) | !is.finite(points$y)
  if (any(bad)) {
    message("miami_plot(): removed ", sum(bad), " non-finite point(s)")
    points <- points[!bad]
  }

  # Chromosome colours: deterministic cycle from the palette, so a given
  # chromosome always receives the same colour in every figure.
  pal <- miami_palette(n_colors = n_colors, palette = palette)
  colour_values <- stats::setNames(
    pal[(axis$chrom - 1L) %% length(pal) + 1L],
    axis$chr_label
  )
   # Create a colour group that uses two colours for each dataset based on
   # chromosome parity (odd/even).
   points[, color_group := ifelse(track == "CAS",
                                 ifelse(chrom %% 2L == 1L, "CAS_odd", "CAS_even"),
                                 ifelse(chrom %% 2L == 1L, "IHD_odd", "IHD_even"))]
   # Define four colours from the BurgYl palette: two for CAS, two for IHD.
   discrete_cols <- miami_palette(4, palette = palette)
   cas_cols <- discrete_cols[1:2]
   ihd_cols <- discrete_cols[3:4]
   colour_values <- c(
     CAS_odd  = cas_cols[1],
     CAS_even = cas_cols[2],
     IHD_odd  = ihd_cols[1],
     IHD_even = ihd_cols[2]
   )

  # -- Symmetric y scale ---------------------------------------------------------
  # Both tracks share one -log10(p) magnitude so the two traits can be
  # compared directly.
  sig_y <- if (is.null(significance)) 0 else -log10(significance)
  y_max <- max(c(top$log10p, bottom$log10p, sig_y), na.rm = TRUE) * 1.04
  brk <- pretty(c(0, y_max), n = 6)
  brk <- brk[brk >= 0 & brk <= y_max]
  all_brk <- sort(unique(c(brk, -brk)))

  x_rng <- diff(range(axis$x_start, axis$x_end))

  # -- Assemble the plot -----------------------------------------------------------
  p <- ggplot2::ggplot(points,
                       ggplot2::aes(x = x, y = y, colour = color_group))

  if (!single && isTRUE(band_odd_chromosomes) && nrow(axis) > 1L) {
    bands <- axis[chrom %% 2L == 1L]
    p <- p + ggplot2::geom_rect(
      data = bands,
      ggplot2::aes(xmin = x_start, xmax = x_end,
                   ymin = -Inf, ymax = Inf),
      fill = "grey96", colour = NA, inherit.aes = FALSE
    )
  }

  p <- p + ggplot2::geom_point(size = point_size, alpha = point_alpha,
                               show.legend = FALSE)

  if (!is.null(significance)) {
    p <- p + ggplot2::geom_hline(
      yintercept = c(sig_y, -sig_y),
      linetype = "dashed", colour = "grey30", linewidth = 0.35
    )
    lab_y <- sig_y + 0.02 * y_max
    p <- p + ggplot2::annotate(
      "label",
      x = max(axis$x_end) - 0.005 * x_rng,
      y = c(lab_y, -lab_y),
      label = sprintf("p = %.0e", significance),
      hjust = 1, vjust = 0.5, size = 2.8, colour = "grey20",
      fill = "white"
    )
  }

  # Trait names inside the panel, near the outer edge of each track.
  x_left <- min(axis$x_start) + 0.015 * x_rng
  p <- p +
    ggplot2::annotate("text", x = x_left, y = 0.955 * y_max,
                      label = top_name, hjust = 0, vjust = 0.5,
                      fontface = "bold", size = 4.6, colour = "grey15") +
    ggplot2::annotate("text", x = x_left, y = -0.955 * y_max,
                      label = bottom_name, hjust = 0, vjust = 0.5,
                      fontface = "bold", size = 4.6, colour = "grey15")

  p <- p +
    ggplot2::scale_colour_manual(values = colour_values) +
    ggplot2::scale_y_continuous(
      limits = c(-y_max, y_max),
      breaks = all_brk,
      labels = abs(all_brk),  # both tracks read as -log10(p) magnitudes
      expand = ggplot2::expansion(mult = c(0.01, 0.01))
    )

  if (single) {
    p <- p + ggplot2::scale_x_continuous(
      breaks = pretty(range(c(points$x, axis$x_end)), n = 8),
      expand = ggplot2::expansion(mult = c(0.02, 0.03))
    )
  } else {
    p <- p + ggplot2::scale_x_continuous(
      breaks = axis$x_center, labels = axis$chr_label,
      expand = ggplot2::expansion(mult = c(0.01, 0.01))
    )
  }

  p + ggplot2::labs(title = title, subtitle = subtitle, caption = caption,
                    x = x_title, y = y_title) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold",
                                         size = ggplot2::rel(1.15)),
      plot.subtitle = ggplot2::element_text(colour = "grey25"),
      plot.caption = ggplot2::element_text(colour = "grey35",
                                           size = ggplot2::rel(0.8),
                                           hjust = 0, lineheight = 1.15),
      axis.text = ggplot2::element_text(colour = "black")
    )
}
