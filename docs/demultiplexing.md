# Demultiplexing

Pooled runs can be demultiplexed by one of two alternative backends. Enable at
most one; enabling both is an error.

## WarpDemuX

`warpdemux.enabled: true`. WarpDemuX classifies barcodes from raw signal, and the
POD5 is split per sample before basecalling.

## LDX (escapepod)

`ldx.enabled: true`. escapepod's CRF barcode basecaller (LDX barcodes, `ldx01` to
`ldx16`) records each read's barcode in a `.p5s` sidecar beside the raw POD5. The
run is basecalled once, whole, and the resulting uBAM is cut per sample, so no POD5
is ever copied or split.

Barcoded samples are given in a YAML samples file:

```yaml
runs:
  - path: /path/to/pooled/run
    samples:
      sample_a: "ldx01"
      sample_b: "ldx02"
```

- `ldx.model` must be a CRF bundle directory. The default is the vendored
  `resources/models/demux/barcode_crf_ldx16_rna004@v0.1.0`.
- Sample barcodes are checked against the bundle's own names when the DAG is built.
- `ldx.gpu: true` requires `ldx.escpod` to name a GPU-enabled `escpod` build; it
  never falls back to the CPU silently.
- `min_crf_margin` and `min_crf_prob` are unset by default: no operating point has
  been measured on dRNA data.
- The sidecar is written beside the raw POD5. If a POD5 is replaced under the same
  name, delete the sidecar and re-run with `--forcerun escapepod_demux`.

`pixi run dry-run-ldx` builds the DAG from a committed fixture and needs no GPU.
`pixi run test-ldx` runs it end to end and needs a GPU for dorado.

The aa-tRNA-seq pipeline's 5' FDX index and 3' EDX adapter split are not supported here.
