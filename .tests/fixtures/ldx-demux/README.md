# LDX demultiplexing test fixture

415 reads of a real pooled, barcoded nanopore run (SQK-RNA004, LDX barcodes),
copied byte-for-byte out of the instrument POD5 with `pod5 filter`; nothing is
synthesised or re-encoded. Taken from the aa-tRNA-seq-pipeline fixture of the
same name, where its construction is documented. It is the only barcoded input in
this repository and is what lets `pixi run dry-run-ldx` and `pixi run test-ldx`
exercise a real pooled run.

`fixture_manifest.tsv` records, per read, the population it was selected as in the
donor run (`ldx01:*`, `ldx02:*`, `ldx08:*`, `ldx05:unclaimed`, `unclassified`).
Those are the donor run's own calls; a fresh `escpod demux` pass differs from them
by a few percent, so tests assert populations are present, not exact counts.

`config/samples-ldx-test.yml` claims `ldx01`, `ldx02` and `ldx08`; `ldx05` is
claimed by no sample and must be routed nowhere.

The fixture is ~4.6 MB. Do not grow it, and do not copy other POD5s into the repo.
