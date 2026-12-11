"""LiftOver CAS GWAS coordinates from GRCh37 (hg19) to GRCh38.

This script is intentionally short and uses only the standard library and
``pandas`` (already a dependency in the repository).  It:

1. Reads ``CAS.tsv.gz`` (tab‑separated, gzip compressed).
2. Writes a temporary BED file where each row is ``chr\tstart\tend\tidx``.
   ``start`` is 0‑based (``base_pair_location - 1``) and ``end`` equals the
   original 1‑based position, so each interval represents a single base.
3. Calls the UCSC ``liftOver`` binary with the provided chain file.
4. Parses the mapped BED, updates the original DataFrame with the new
   ``chromosome`` and ``base_pair_location`` (converted back to 1‑based),
   and writes the result to ``task3/CAS_GRCh38.tsv.gz``.
5. Writes any unmapped rows to ``task3/CAS_unmapped.bed`` (still in BED
   format with the original coordinates).

The script prints a short report of mapped vs. unmapped counts.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Tuple

import pandas as pd


def _make_bed(df: pd.DataFrame, bed_path: Path) -> None:
    """Write a BED file with a numeric index column.

    Columns: chrom, start (0‑based), end, idx (row index in ``df``).
    """
    # Ensure chromosome strings start with "chr" for liftOver compatibility.
    chrom = df["chromosome"].astype(str)
    if not chrom.str.startswith("chr").all():
        chrom = "chr" + chrom
    start = df["base_pair_location"].astype(int) - 1
    end = df["base_pair_location"].astype(int)
    idx = df.index.astype(int)
    bed_df = pd.DataFrame({"chrom": chrom, "start": start, "end": end, "idx": idx})
    bed_df.to_csv(bed_path, sep="\t", header=False, index=False)


def _run_liftover(bed_in: Path, chain: Path, mapped_out: Path, unmapped_out: Path) -> None:
    """Execute the UCSC ``liftOver`` command.

    The command is expected to be on the PATH (``which liftOver`` returns a
    binary in the environment).  Errors raise ``RuntimeError``.
    """
    cmd = ["liftOver", str(bed_in), str(chain), str(mapped_out), str(unmapped_out)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"liftOver failed: {result.stderr}")


def _process_mapped(
    df: pd.DataFrame, mapped_bed: Path
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Return ``(mapped_df, unmapped_df)`` based on the liftOver result.

    ``mapped_bed`` contains the original columns plus the updated coordinates.
    Unmapped rows are those whose ``idx`` is not present in ``mapped_bed``.
    """
    # Load mapped BED – it has the same 4 columns as input (chrom,start,end,idx)
    mapped = pd.read_csv(
        mapped_bed,
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "idx"],
        dtype={"chrom": str, "start": int, "end": int, "idx": int},
    )
    # Join on idx to bring new coordinates into original df
    merged = df.merge(
        mapped[["idx", "chrom", "start"]], left_index=True, right_on="idx", how="left"
    )
    # Rows with a mapping have a non‑null ``chrom`` value from the liftOver result
    mapped_mask = merged["chrom"].notna()
    mapped_df = merged.loc[mapped_mask].copy()
    # Update chromosome (remove the leading "chr") and convert to 1‑based position
    mapped_df["chromosome"] = mapped_df["chrom"].str.replace("^chr", "", regex=True)
    mapped_df["base_pair_location"] = mapped_df["start"] + 1
    # Keep only the original GWAS columns in the final output
    mapped_df = mapped_df[df.columns]

    # Unmapped rows are the complement
    unmapped_df = merged.loc[~mapped_mask].copy()
    # For the BED we keep the original chrom/start/end (0‑based) plus idx
    unmapped_bed = unmapped_df[["chromosome", "base_pair_location"]].copy()
    unmapped_bed["start"] = unmapped_bed["base_pair_location"] - 1
    unmapped_bed["end"] = unmapped_bed["base_pair_location"]
    unmapped_bed["idx"] = unmapped_bed.index
    # Reorder columns to BED order
    unmapped_bed = unmapped_bed[["chromosome", "start", "end", "idx"]]
    return mapped_df, unmapped_bed


def main() -> int:
    parser = argparse.ArgumentParser(description="LiftOver CAS GWAS coordinates from hg19 to hg38.")
    parser.add_argument(
        "--input",
        default=str(Path("OBiWoW-2026-responsible-ai/data/gwas/CAS.tsv.gz")),
        help="Path to the input CAS .tsv.gz file (GRCh37).",
    )
    parser.add_argument(
        "--chain",
        default=str(Path("OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz")),
        help="LiftOver chain file.",
    )
    parser.add_argument(
        "--out-mapped",
        default=str(Path("task3/CAS_GRCh38.tsv.gz")),
        help="Path for the mapped output (gzipped TSV).",
    )
    parser.add_argument(
        "--out-unmapped",
        default=str(Path("task3/CAS_unmapped.bed")),
        help="Path for the unmapped records (BED).",
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    chain_path = Path(args.chain)
    out_mapped = Path(args.out_mapped)
    out_unmapped = Path(args.out_unmapped)

    # Read input GWAS table
    df = pd.read_csv(input_path, sep="\t")

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_dir = Path(tmpdir)
        bed_in = tmp_dir / "cas_input.bed"
        mapped_bed = tmp_dir / "mapped.bed"
        unmapped_bed = tmp_dir / "unmapped.bed"

        _make_bed(df, bed_in)
        _run_liftover(bed_in, chain_path, mapped_bed, unmapped_bed)
        mapped_df, unmapped_df = _process_mapped(df, mapped_bed)

        # Write results
        out_mapped.parent.mkdir(parents=True, exist_ok=True)
        mapped_df.to_csv(out_mapped, sep="\t", index=False, compression="gzip")
        out_unmapped.parent.mkdir(parents=True, exist_ok=True)
        unmapped_df.to_csv(out_unmapped, sep="\t", header=False, index=False)

    # Report counts
    print(f"Mapped records: {mapped_df.shape[0]}")
    print(f"Unmapped records: {unmapped_df.shape[0]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
