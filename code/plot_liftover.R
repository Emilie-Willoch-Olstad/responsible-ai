#!/usr/bin/env Rscript

# Plot hg19 → hg38 liftOver mapping for chromosome 9 and chromosome 19.
# All code is placed in the repository's 'code' directory as requested.

library(data.table)
library(ggplot2)

# Absolute path to the chain file
chain_path <- "/workspaces/responsible-ai/OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz"

raw_lines <- readLines(gzfile(chain_path, "rt"))
cat('Number of lines read from chain file:', length(raw_lines), '\n')

target_chrs <- c("chr9", "chr19")
blocks <- list()

i <- 1L
while (i <= length(raw_lines)) {
  line <- raw_lines[i]
    if (startsWith(line, "chain")) {
      parts <- strsplit(line, "[[:space:]]+")[[1]]
      if (length(parts) >= 13) {
        qName <- parts[8]
        cat('Header qName =', qName, '\n')
      blockCount <- as.integer(parts[13])
      if (is.na(blockCount)) blockCount <- 0L
      if (qName %in% target_chrs) {
        cat('Processing header (', qName, ') at line', i, '\n')
        tPos <- as.integer(parts[6]) + 1L   # convert 0‑based to 1‑based
        qPos <- as.integer(parts[11]) + 1L
        for (b in seq_len(blockCount)) {
          i <- i + 1L
          blk <- strsplit(raw_lines[i], "[[:space:]]+")[[1]]
          size <- as.integer(blk[1])
          if (is.na(size) || size == 0) next
          dt <- ifelse(length(blk) >= 2, as.integer(blk[2]), 0L)
          dq <- ifelse(length(blk) >= 3, as.integer(blk[3]), 0L)
          blocks[[length(blocks) + 1L]] <- data.table(
            chr       = qName,
            src_start = qPos,
            src_end   = qPos + size - 1L,
            tgt_start = tPos,
            tgt_end   = tPos + size - 1L
          )
          qPos <- qPos + size + dq
          tPos <- tPos + size + dt
        }
      } else {
        # Skip the block lines belonging to chromosomes we do not need
        i <- i + blockCount
      }
    }
  }
  i <- i + 1L
}

df <- rbindlist(blocks, fill = TRUE)
cat('Collected', nrow(df), 'blocks (', paste(table(df$chr), collapse = ", "), ')\n')

if (nrow(df) == 0) stop('No mapping blocks were collected – something went wrong')

p <- ggplot(df, aes(x = src_start, xend = src_end,
                    y = tgt_start, yend = tgt_end)) +
  geom_segment(colour = "steelblue") +
  facet_wrap(~ chr, ncol = 2, scales = "free") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "darkgrey") +
  labs(title = "hg19 → hg38 liftOver mapping (chr9 & chr19)",
       x = "hg19 coordinate (bp)",
       y = "hg38 coordinate (bp)") +
  theme_minimal() +
  theme(strip.background = element_rect(fill = "#f0f0f0"),
        strip.text = element_text(face = "bold"))

output_file <- "liftover_chr9_19.png"
ggsave(output_file, plot = p, width = 12, height = 6, dpi = 300)
cat('Figure saved as', output_file, '\n')
