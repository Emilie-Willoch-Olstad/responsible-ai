"""Plot hg19 to hg38 liftover chain mappings for chromosomes 9 and 19.

This script parses the UCSC liftOver chain file (``hg19ToHg38.over.chain.gz``)
and creates a two‑panel figure:

* **Left panel** – chromosome 9
* **Right panel** – chromosome 19

For each alignment block the start coordinate in hg19 (x‑axis) is plotted
against the start coordinate in hg38 (y‑axis).  A dashed ``y = x`` diagonal
is added to each panel to illustrate regions where the coordinates are
unchanged after liftOver.

The resulting PNG is written to ``task3/chain_chr9_chr19.png`` relative to
the repository root.

The script can be executed directly (``python plot_liftover.py``) and does
not require any external tools beyond the Python standard library and the
packages that are already listed in ``scripts/check_python.py`` (numpy,
pandas, matplotlib, pysam).  It uses ``gzip`` to read the compressed chain
file and parses the plain‑text chain format as described in the UCSC
documentation.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def parse_chain_file(
    chain_path: Path, chromosomes: List[str]
) -> Dict[str, List[Tuple[int, int]]]:
    """Parse a UCSC ``.over.chain.gz`` file.

    Parameters
    ----------
    chain_path:
        Path to the ``.over.chain.gz`` file.
    chromosomes:
        List of source chromosome names (hg19) to extract (e.g. ``["chr9",
        "chr19"]``).

    Returns
    -------
    dict
        Mapping ``chromosome -> list of (src_start, dst_start)`` where each
        tuple corresponds to the start of an alignment block.
    """

    mapping: Dict[str, List[Tuple[int, int]]] = {c: [] for c in chromosomes}

    # The chain file is line‑oriented; each chain begins with a line that
    # starts with the word ``chain`` followed by 12 fields.  Subsequent lines
    # describe alignment blocks: ``size [src_gap dst_gap]``.  A line with only
    # ``size`` marks the final block of the chain.
    with gzip.open(chain_path, "rt") as handle:
        src_chr = None
        src_pos = dst_pos = None
        for line in handle:
            line = line.strip()
            if not line:
                # End of a chain – reset state
                src_chr = None
                src_pos = dst_pos = None
                continue

            if line.startswith("chain"):
                # Header line format (UCSC chain format):
                # chain <score> <srcChr> <srcSize> <srcStrand> <srcStart> <srcEnd>
                #       <dstChr> <dstSize> <dstStrand> <dstStart> <dstEnd> [chainId]
                parts = line.split()
                if len(parts) < 12:
                    # malformed header – skip it
                    continue
                src_chr = parts[2]
                if src_chr not in chromosomes:
                    # Skip this chain but keep state cleared so block lines are ignored
                    src_chr = None
                    continue
                src_start = int(parts[5])
                dst_start = int(parts[10])
                src_pos = src_start
                dst_pos = dst_start
                continue

            # If we are not inside a chain of interest, skip parsing block lines
            if src_chr is None:
                continue

            # Block lines: ``size [src_gap dst_gap]``
            parts = line.split()
            size = int(parts[0])
            # Record the start of this block
            mapping[src_chr].append((src_pos, dst_pos))
            # Determine gaps – they may be omitted for the final line
            src_gap = int(parts[1]) if len(parts) > 1 else 0
            dst_gap = int(parts[2]) if len(parts) > 2 else 0
            # Advance positions for the next block
            src_pos += size + src_gap
            dst_pos += size + dst_gap

    return mapping


def plot_mappings(
    mapping: Dict[str, List[Tuple[int, int]]], output_path: Path
) -> None:
    """Create a two‑panel scatter plot of liftOver mappings.

    Parameters
    ----------
    mapping:
        Dictionary produced by :func:`parse_chain_file`.
    output_path:
        Destination PNG file.
    """
    fig, axes = plt.subplots(1, 2, figsize=(12, 6), sharex=False, sharey=False)
    chrom_order = ["chr9", "chr19"]
    for ax, chrom in zip(axes, chrom_order):
        data = mapping.get(chrom, [])
        if not data:
            ax.set_title(f"{chrom} – no data")
            continue
        src_coords, dst_coords = zip(*data)
        ax.scatter(src_coords, dst_coords, s=1, alpha=0.6, color="steelblue")
        ax.set_xlabel("hg19 coordinate (bp)")
        ax.set_ylabel("hg38 coordinate (bp)")
        ax.set_title(f"{chrom}")
        # Diagonal line for reference
        min_coord = min(min(src_coords), min(dst_coords))
        max_coord = max(max(src_coords), max(dst_coords))
        ax.plot([min_coord, max_coord], [min_coord, max_coord], "k--", lw=0.8)
        ax.set_xlim(min_coord, max_coord)
        ax.set_ylim(min_coord, max_coord)

    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def main() -> int:
    # Resolve paths relative to the repository root.  The script can be run
    # from any working directory.
    # ``parents[1]`` points to the repository root (``/workspaces/responsible-ai``)
    repo_root = Path(__file__).resolve().parents[1]
    chain_file = repo_root / "OBiWoW-2026-responsible-ai" / "data" / "liftover" / "hg19ToHg38.over.chain.gz"
    if not chain_file.is_file():
        sys.stderr.write(f"Chain file not found: {chain_file}\n")
        return 1

    chromosomes = ["chr9", "chr19"]
    mapping = parse_chain_file(chain_file, chromosomes)
    output_png = repo_root / "task3" / "chain_chr9_chr19.png"
    plot_mappings(mapping, output_png)
    print(f"Figure saved to {output_png}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
