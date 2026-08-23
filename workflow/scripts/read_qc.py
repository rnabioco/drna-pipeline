#!/usr/bin/env python
"""Read-level QC for dRNA: length, quality, and how much of a transcript a read covers.

One pass over the final BAM produces two tables.

**`--out-distributions`** is long-form `sample / metric / bin / count`, one row
per occupied histogram bin. Histograms rather than per-read rows because these
are whole-run distributions and a per-read table for a 5M-read flowcell is
gigabytes for a plot that bins them anyway. Metrics:

    read_length         query length of the primary record
    aligned_length      query bases inside the alignment (soft clips excluded)
    aligned_frac        aligned_length / read_length
    mapq                mapping quality, exact
    mean_qscore         dorado's `qs`, or computed from the quality string
    ref_coverage_frac   reference bases spanned / reference length
    dist_from_5p        reference_start, i.e. bases of the transcript missing
                        from the read's 5' end
    dist_from_3p        reference length - reference_end
    polya_length        dorado's `pt`, present only under --estimate-poly-a

**`--out-transcripts`** is one row per reference sequence with at least one read.

Both of the distance metrics and everything derived from a reference length are
meaningful only when the reference is a transcriptome. In genome mode a contig
is a chromosome, "distance from the 5' end" is a distance from the start of
chromosome 1, and a coverage fraction is a read length divided by 250 Mb — so
under `--mode genome` those metrics are omitted and the transcript table is
written with its header only. The rule still declares both files so the DAG does
not change shape with the alignment mode.

Why this exists: dRNA sequences 3' -> 5' and stops when the motor falls off, so
reads are truncated at the 5' end. The fraction of reads reaching the annotated
5' end is the primary completeness/degradation signal for the assay, and nothing
else in this pipeline measures it. `bcerror` is per reference position and
coverage bedgraphs are per base; neither answers "how many reads are full
length".
"""

from __future__ import annotations

import argparse
import gzip
import math
from collections import Counter, defaultdict

import pysam


def bin_value(value, width):
    """Lower edge of the histogram bin holding `value`."""
    if width == 1:
        return int(value)
    return int(math.floor(value / width) * width)


def mean_qscore_from_quals(quals):
    """Mean read qscore, averaged over error probability rather than phred.

    Averaging phred scores directly overstates quality, because phred is a log
    scale: two bases at Q10 and Q30 are a 10% and a 0.1% error rate, a mean
    error rate of 5.05%, which is Q13 — not the Q20 a naive mean reports. This
    is the same convention dorado's `qs` tag uses, so the fallback and the tag
    stay comparable.
    """
    if not len(quals):
        return None
    error = sum(10.0 ** (-q / 10.0) for q in quals) / len(quals)
    if error <= 0:
        return 60
    return int(round(-10.0 * math.log10(error)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out-distributions", required=True)
    ap.add_argument("--out-transcripts", required=True)
    ap.add_argument(
        "--mode",
        choices=("transcriptome", "genome"),
        default="transcriptome",
        help="Reference type. Under 'genome', reference-relative metrics are "
        "omitted; see the module docstring.",
    )
    ap.add_argument(
        "--length-bin",
        type=int,
        default=50,
        help="Histogram bin width for the length metrics, in bases (default 50)",
    )
    ap.add_argument(
        "--full-length-tolerance",
        type=int,
        default=50,
        help="A read counts as full length when it starts within this many "
        "bases of the transcript 5' end and ends within this many of the 3' "
        "end (default 50)",
    )
    args = ap.parse_args()

    per_reference = args.mode == "transcriptome"
    tol = args.full_length_tolerance

    # metric -> Counter of bin -> n reads
    hist = defaultdict(Counter)
    # reference -> running totals; means rather than medians so that memory is
    # O(references) instead of O(reads)
    transcripts = defaultdict(
        lambda: {
            "n_reads": 0,
            "n_full_length": 0,
            "n_5p_complete": 0,
            "sum_cov_frac": 0.0,
            "sum_dist_5p": 0,
            "sum_dist_3p": 0,
        }
    )

    n_primary = 0
    bam = pysam.AlignmentFile(args.bam, "rb")
    ref_lengths = dict(zip(bam.references, bam.lengths))

    for read in bam:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        n_primary += 1

        read_length = read.query_length or read.infer_read_length() or 0
        aligned_length = read.query_alignment_length or 0

        hist["read_length"][bin_value(read_length, args.length_bin)] += 1
        hist["aligned_length"][bin_value(aligned_length, args.length_bin)] += 1
        if read_length:
            frac = min(aligned_length / read_length, 1.0)
            hist["aligned_frac"][bin_value(frac * 100, 1)] += 1
        hist["mapq"][read.mapping_quality] += 1

        if read.has_tag("qs"):
            hist["mean_qscore"][int(round(float(read.get_tag("qs"))))] += 1
        else:
            qscore = mean_qscore_from_quals(read.query_qualities or [])
            if qscore is not None:
                hist["mean_qscore"][qscore] += 1

        # dorado --estimate-poly-a; -1 means "estimated and failed", which is
        # a different statement from "not estimated" and is kept as its own bin
        if read.has_tag("pt"):
            hist["polya_length"][bin_value(int(read.get_tag("pt")), 10)] += 1

        if not per_reference:
            continue

        ref_length = ref_lengths.get(read.reference_name)
        if not ref_length:
            continue

        dist_5p = read.reference_start
        dist_3p = ref_length - read.reference_end
        cov_frac = min((read.reference_end - read.reference_start) / ref_length, 1.0)

        hist["ref_coverage_frac"][bin_value(cov_frac * 100, 1)] += 1
        hist["dist_from_5p"][bin_value(dist_5p, args.length_bin)] += 1
        hist["dist_from_3p"][bin_value(dist_3p, args.length_bin)] += 1

        entry = transcripts[read.reference_name]
        entry["n_reads"] += 1
        entry["sum_cov_frac"] += cov_frac
        entry["sum_dist_5p"] += dist_5p
        entry["sum_dist_3p"] += dist_3p
        if dist_5p <= tol:
            entry["n_5p_complete"] += 1
            if dist_3p <= tol:
                entry["n_full_length"] += 1

    bam.close()

    with gzip.open(args.out_distributions, "wt") as out:
        out.write("sample\tmetric\tbin\tcount\n")
        for metric in sorted(hist):
            for value, count in sorted(hist[metric].items()):
                out.write(f"{args.sample}\t{metric}\t{value}\t{count}\n")

    columns = [
        "sample",
        "reference",
        "ref_length",
        "n_reads",
        "n_full_length",
        "pct_full_length",
        "n_5p_complete",
        "pct_5p_complete",
        "mean_ref_coverage_frac",
        "mean_dist_from_5p",
        "mean_dist_from_3p",
    ]
    with gzip.open(args.out_transcripts, "wt") as out:
        out.write("\t".join(columns) + "\n")
        for reference, entry in sorted(transcripts.items()):
            n = entry["n_reads"]
            out.write(
                "\t".join(
                    str(v)
                    for v in (
                        args.sample,
                        reference,
                        ref_lengths[reference],
                        n,
                        entry["n_full_length"],
                        f"{100 * entry['n_full_length'] / n:.2f}",
                        entry["n_5p_complete"],
                        f"{100 * entry['n_5p_complete'] / n:.2f}",
                        f"{entry['sum_cov_frac'] / n:.4f}",
                        f"{entry['sum_dist_5p'] / n:.1f}",
                        f"{entry['sum_dist_3p'] / n:.1f}",
                    )
                )
                + "\n"
            )

    print(f"{args.sample}: {n_primary:,} primary alignments")
    if per_reference:
        total_full = sum(e["n_full_length"] for e in transcripts.values())
        total_5p = sum(e["n_5p_complete"] for e in transcripts.values())
        total = sum(e["n_reads"] for e in transcripts.values())
        if total:
            print(
                f"  {total_5p:,} ({100 * total_5p / total:.2f}%) reach the "
                f"transcript 5' end within {tol} nt"
            )
            print(
                f"  {total_full:,} ({100 * total_full / total:.2f}%) are full "
                f"length (both ends within {tol} nt)"
            )
    else:
        print("  genome mode: reference-relative metrics omitted")


if __name__ == "__main__":
    main()
