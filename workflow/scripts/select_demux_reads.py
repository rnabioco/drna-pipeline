#!/usr/bin/env python
"""
Select the reads `escpod demux` assigned to one or more samples.

Each sample owns one barcode code, as the model emits it (`ldx01`). A read
belongs to the sample whose code matches the read's call in the classifications
CSV written by `escpod demux --classifications`:

    read_id,barcode,confidence,crf_logp,crf_margin,...

Gate. `--gate NATS` calls a read `unclassified` when its `crf_margin` (the
lattice margin, present when escpod ran with --ref-scores) is below NATS or
missing. escpod applies the same gate itself when given --min-crf-margin;
re-applying it here is a no-op, and makes the selection correct for a CSV
written without it.

Split children. dorado splits a concatenated read into children with NEW ids,
recorded in the `pi:Z` tag. Demux only ever saw the parent, so a child inherits
its parent's assignment when a parent map (`--parents`, `child<TAB>parent`) is
given.

Memory is bounded by the reads assigned to a configured code, not by the run.

usage:
  select_demux_reads.py --classifications run/classifications.csv \\
                        --sample sampleA=ldx01 --sample sampleB=ldx02 \\
                        [--gate 1.0] [--parents run/split_parents.tsv] \\
                        --output read_ids.txt [--summary summary.tsv]

`unclassified` never matches a configured code, so it needs no special handling.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict


class SelectionError(ValueError):
    """The arguments do not describe a selection that can be made."""


def parse_samples(items):
    """`NAME=code` items -> {name: code}; two samples may not share a code."""
    samples = {}
    for item in items:
        name, sep, code = item.partition("=")
        if not sep or not name or not code:
            raise SelectionError(f"--sample expects NAME=CODE, got {item!r}")
        if name in samples:
            raise SelectionError(f"--sample {name!r} given twice")
        samples[name] = code
    if not samples:
        raise SelectionError("at least one --sample is required")
    owners = defaultdict(list)
    for name, code in samples.items():
        owners[code].append(name)
    for code, names in owners.items():
        if len(names) > 1:
            raise SelectionError(
                f"samples {', '.join(sorted(names))} share barcode {code!r}; "
                "each barcode may belong to one sample"
            )
    return samples


def read_calls(path, wanted, gate=None):
    """{read_id: code} for rows whose (gated) call is one of `wanted`."""
    calls = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise SelectionError(f"{path}: empty file")
        if "read_id" not in reader.fieldnames or "barcode" not in reader.fieldnames:
            raise SelectionError(
                f"{path}: no `read_id`/`barcode` columns (columns: "
                f"{reader.fieldnames}); this is not a single-model escpod "
                "classifications CSV"
            )
        if gate is not None and "crf_margin" not in reader.fieldnames:
            raise SelectionError(
                "a --gate was given but the CSV carries no crf_margin column; "
                "run escpod demux with --ref-scores"
            )
        for row in reader:
            code = row["barcode"]
            if code not in wanted:
                continue
            if gate is not None:
                try:
                    if float(row["crf_margin"]) < gate:
                        continue
                except (TypeError, ValueError):
                    continue  # unclassified rows carry no margin
            calls[row["read_id"]] = code
    return calls


def select_reads(path, samples, gate=None):
    """{sample: set(read_id)}."""
    by_code = {code: name for name, code in samples.items()}
    calls = read_calls(path, set(by_code), gate)
    assigned = {name: set() for name in samples}
    for read_id, code in calls.items():
        assigned[by_code[code]].add(read_id)
    return assigned


def add_split_children(assigned, parents_path):
    """Give each split child its parent's assignment. Returns children added per sample."""
    owner = {}
    for name, reads in assigned.items():
        for read_id in reads:
            owner[read_id] = name
    added = defaultdict(int)
    with open(parents_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            child, parent = line.rstrip("\n").split("\t")
            name = owner.get(parent)
            if name is not None:
                assigned[name].add(child)
                added[name] += 1
    return added


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--classifications", required=True, metavar="CSV")
    parser.add_argument("--gate", type=float, metavar="NATS")
    parser.add_argument("--sample", action="append", default=[], metavar="NAME=CODE")
    parser.add_argument(
        "--parents", help="split_parents.tsv (child<TAB>parent): children inherit"
    )
    parser.add_argument("--output", required=True, help="Read ids, one per line")
    parser.add_argument(
        "--summary", help="Per-sample counts as TSV: sample, assigned, split_children"
    )
    args = parser.parse_args(argv)

    try:
        samples = parse_samples(args.sample)
        assigned = select_reads(args.classifications, samples, args.gate)
    except SelectionError as exc:
        parser.error(str(exc))

    children = add_split_children(assigned, args.parents) if args.parents else {}

    union = set().union(*assigned.values())
    with open(args.output, "w") as fh:
        fh.writelines(f"{read_id}\n" for read_id in sorted(union))
    if args.summary:
        with open(args.summary, "w") as fh:
            fh.write("sample\tassigned\tsplit_children\n")
            for name in samples:
                n_children = children.get(name, 0)
                fh.write(f"{name}\t{len(assigned[name]) - n_children}\t{n_children}\n")

    for name, code in samples.items():
        n_children = children.get(name, 0)
        print(
            f"{name} ({code}): {len(assigned[name]) - n_children} assigned reads, "
            f"{n_children} split children",
            file=sys.stderr,
        )
    empty = [name for name, reads in assigned.items() if not reads]
    if empty:
        sys.exit(
            f"ERROR: no reads were assigned to sample(s) {', '.join(empty)}.\n"
            f"Check the per-barcode counts in the demux_summary.tsv.gz beside "
            f"{args.classifications}."
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
