"""
LDX demultiplexing: the committed fixture, the configs that point at it, and the
DAG they build. All of this runs in CI (no GPU). The tests that need a completed
run (`pixi run test-ldx`, GPU for dorado) skip without one.

Barcode routing is decided from raw signal before basecalling, so it is
deterministic; per-barcode counts are asserted against the manifest only loosely
(the manifest records the donor run's own calls, made at a different operating
point than a fresh `escpod demux` pass).
"""

import json
import shutil
import subprocess
from collections import Counter
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
FIXTURE = REPO_ROOT / ".tests" / "fixtures" / "ldx-demux"
CONFIG = REPO_ROOT / "config" / "config-ldx-test.yml"
SAMPLES = REPO_ROOT / "config" / "samples-ldx-test.yml"
BASE = REPO_ROOT / "config" / "config-base.yml"
OUTPUTS = REPO_ROOT / ".tests" / "outputs-ldx"


def manifest_counts():
    counts = Counter()
    with open(FIXTURE / "fixture_manifest.tsv") as fh:
        next(fh)
        for line in fh:
            counts[line.rstrip("\n").split("\t")[1].split(":")[0]] += 1
    return counts


def samples():
    return yaml.safe_load(SAMPLES.read_text())["runs"][0]["samples"]


def snakemake(*args):
    exe = shutil.which("snakemake")
    assert exe, "snakemake not on PATH"
    return subprocess.run(
        [exe, "-n", "--configfile", str(CONFIG), *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )


def test_fixture_is_present_and_small():
    pod5s = list((FIXTURE / "run" / "pod5").glob("*.pod5"))
    assert len(pod5s) == 1
    assert pod5s[0].stat().st_size < 10 * 1024 * 1024


def test_manifest_has_every_population():
    counts = manifest_counts()
    assert sum(counts.values()) == 415
    for code in samples().values():
        assert counts[code] > 0, f"fixture has no reads for {code}"
    assert counts["unclassified"] > 0


def test_samples_use_bundle_vocabulary():
    meta = json.loads(
        (
            REPO_ROOT
            / yaml.safe_load(BASE.read_text())["ldx"]["model"]
            / "metadata.json"
        ).read_text()
    )
    emitted = {b["name"] for b in meta["barcodes"]}
    assert set(samples().values()) <= emitted


def test_samples_point_at_the_fixture():
    run = yaml.safe_load(SAMPLES.read_text())["runs"][0]["path"]
    assert (REPO_ROOT / run / "pod5").is_dir()


def test_test_config_runs_on_cpu():
    assert yaml.safe_load(CONFIG.read_text())["ldx"]["gpu"] is False


def test_dry_run_builds_ldx_dag_without_pod5_copies():
    res = snakemake()
    assert res.returncode == 0, res.stderr[-2000:]
    out = res.stdout
    for rule in (
        "escapepod_demux",
        "rebasecall_ldx_run",
        "split_ldx_run",
        "split_ldx_ubam",
    ):
        assert rule in out
    assert "split_pod5" not in out and "merge_pods" not in out


def test_both_backends_enabled_is_an_error():
    res = snakemake("--config", 'warpdemux={"enabled": true}')
    assert res.returncode != 0
    assert "enable exactly one" in res.stderr + res.stdout


def test_missing_model_is_an_error():
    res = snakemake("--config", 'ldx={"model": "resources/models/demux/nope"}')
    assert res.returncode != 0
    assert "ldx.model is not a directory" in res.stderr + res.stdout


def test_retired_nbc_bundle_is_refused(tmp_path):
    bundle = (
        REPO_ROOT / "resources" / "models" / "demux" / "barcode_crf_nbc16_rna004@v0.0.0"
    )
    bundle.mkdir()
    try:
        res = snakemake(
            "--config", f'ldx={{"model": "{bundle.relative_to(REPO_ROOT)}"}}'
        )
        assert res.returncode != 0
        assert "retired nbc bundle" in res.stderr + res.stdout
    finally:
        bundle.rmdir()


def test_unknown_barcode_fails_at_dag_time(tmp_path):
    bad = tmp_path / "samples.yml"
    bad.write_text(
        yaml.safe_dump(
            {"runs": [{"path": str(FIXTURE / "run"), "samples": {"x": "ldx99"}}]}
        )
    )
    res = snakemake("--config", f"samples={bad}")
    assert res.returncode != 0
    assert "not declared by the demux bundle" in res.stderr + res.stdout


needs_run = pytest.mark.skipif(
    not (OUTPUTS / "bam" / "final").exists(),
    reason="no completed LDX run (needs a GPU)",
)


@needs_run
def test_every_sample_has_a_final_bam():
    for name in samples():
        assert (OUTPUTS / "bam" / "final" / name / f"{name}.bam").exists()


@needs_run
def test_no_pod5_was_written():
    assert not list(OUTPUTS.rglob("*.pod5"))
