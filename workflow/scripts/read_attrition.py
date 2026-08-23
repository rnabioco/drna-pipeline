#!/usr/bin/env python
"""Where a run's reads are lost, as one table, every run.

Ported from the aa-tRNA-seq pipeline (issue #111 there), reshaped for dRNA. The
motivating failure is not tRNA-specific: every gate's loss was already implicit
in some artifact, but only as a difference between two rows in two different
files, so nobody looked, and a 12.37% drop survived every run until someone
reconstructed the cascade by hand. Emitting this by default is the cheap way to
make the next such loss self-announcing.

The tRNA cascade's last two gates (CCA anchoring, charge calling) have no dRNA
analogue and are gone. Two gates take their place:

  aligned -> final       `transfer_tags.py` keeps primary records only, and
                         drops any aligned read it cannot find in the
                         rebasecalled uBAM. Normally zero; nonzero means the
                         tag injection is losing reads.
  final -> mod-tagged    reads still carrying an `MM` tag. This is the only
                         check that the MM/ML round-trip through FASTQ actually
                         survived: nothing else in the pipeline fails loudly
                         when it does not, and `modkit pileup` on a BAM with no
                         MM tags exits 0 and writes an empty BED.

Sources, all of which survive `cleanup_intermediates`:

  demux_summary.tsv.gz    barcode assignment, `unclassified` among the barcodes
  align_stats.tsv.gz      per sample: `unmapped` (i.e. post-basecall, before
                          alignment), `aligned`, `final`, `mod_tagged`

One property of this cascade is not obvious and is handled explicitly:

**Basecalling can emit MORE reads than it consumes** — dorado splits concatemers
into sub-reads with fresh IDs, so `basecalled` routinely exceeds `assigned` by
~0.5%. A negative loss is reported as a split gain, not clamped silently. It is
also the alarm for a POD5 written with non-uniform signal batches, where dorado
skips unreadable reads without erroring and this figure goes sharply negative
(escapepod-rs#195 cost one aa-tRNA-seq run 10.6% that way, and it looked like
biology).
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import pandas as pd

# align_stats `info` value -> cascade stage name. `unmapped` is what
# get_align_stats.py calls the rebasecalled uBAM, which is pre-alignment rather
# than unmappable; renamed here so the table reads as a pipeline stage.
STAGE = {
    "unmapped": "basecalled",
    "aligned": "aligned",
    "final": "final",
    "mod_tagged": "mod-tagged",
}


def _read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--align-stats", type=Path, nargs="+", required=True)
    ap.add_argument("--demux-summary", type=Path, nargs="*", default=[])
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    totals = {stage: 0 for stage in STAGE.values()}
    for path in args.align_stats:
        df = _read_tsv(path)
        for _, row in df.iterrows():
            stage = STAGE.get(row["info"])
            if stage:
                totals[stage] += int(row["n_reads"])

    # Demux is per-run, not per-sample, and counts every read on the flowcell
    # including the ones no sample claims. Absent when demux is off.
    sequenced = assigned = None
    for path in args.demux_summary:
        with gzip.open(path, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            counts: dict[str, int] = {}
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                row = dict(zip(header, fields))
                counts[row["predicted_barcode"]] = int(row["n_reads"])
        sequenced = (sequenced or 0) + sum(counts.values())
        assigned = (assigned or 0) + sum(
            n for bc, n in counts.items() if bc != "unclassified"
        )

    rows = []
    if sequenced is not None:
        rows.append(
            (
                "sequenced",
                "barcode assigned",
                sequenced,
                assigned,
                sequenced - assigned,
                "no barcode decoded",
            )
        )
        rows.append(
            (
                "barcode assigned",
                "basecalled",
                assigned,
                totals["basecalled"],
                assigned - totals["basecalled"],
                "basecaller could not read the signal",
            )
        )
    rows.append(
        (
            "basecalled",
            "aligned",
            totals["basecalled"],
            totals["aligned"],
            totals["basecalled"] - totals["aligned"],
            "no alignment to the reference",
        )
    )
    rows.append(
        (
            "aligned",
            "final",
            totals["aligned"],
            totals["final"],
            totals["aligned"] - totals["final"],
            "dropped during tag injection",
        )
    )
    rows.append(
        (
            "final",
            "mod-tagged",
            totals["final"],
            totals["mod-tagged"],
            totals["final"] - totals["mod-tagged"],
            "no MM tag: modification calls did not survive the FASTQ round-trip",
        )
    )

    cascade = pd.DataFrame(
        rows,
        columns=["from_stage", "to_stage", "entered", "retained", "lost", "reason"],
    )
    cascade["pct_lost"] = (
        100 * cascade["lost"] / cascade["entered"].where(cascade["entered"] > 0)
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    cascade.to_csv(args.output, sep="\t", index=False)

    print("read attrition")
    for _, row in cascade.iterrows():
        pct = "  n/a" if pd.isna(row.pct_lost) else f"{row.pct_lost:5.2f}%"
        print(
            f"  {row.from_stage:>18} -> {row.to_stage:<12} lost {row.lost:>9,} ({pct})"
        )

    if sequenced is not None:
        gain = totals["basecalled"] - assigned
        if gain > 0:
            print(f"  basecalling emitted {gain:+,} sub-reads from split concatemers")
        elif gain < 0:
            print(
                f"  WARNING basecalling LOST {-gain:,} reads outright — check the "
                f"input POD5s for non-uniform signal batches (escapepod-rs#195)"
            )

    # The one gate whose expected loss is exactly zero, so any loss is a bug
    # rather than a rate to report.
    n_untagged = totals["final"] - totals["mod-tagged"]
    if totals["final"] and n_untagged:
        print(
            f"  WARNING {n_untagged:,} of {totals['final']:,} final reads "
            f"({100 * n_untagged / totals['final']:.2f}%) carry no MM tag — "
            f"modification pileups are computed over the remainder only"
        )


if __name__ == "__main__":
    main()
