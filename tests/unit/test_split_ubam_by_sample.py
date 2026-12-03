"""split_ubam_by_sample.py: one pass over a run uBAM, one BAM per sample."""

import pysam
import pytest
import split_ubam_by_sample as split


def make_ubam(path, names):
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}})
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for n in names:
            rec = pysam.AlignedSegment(header)
            rec.query_name, rec.query_sequence, rec.flag = n, "ACGT", 4
            rec.query_qualities = pysam.qualitystring_to_array("IIII")
            out.write(rec)


def names_in(path):
    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as f:
        return [r.query_name for r in f.fetch(until_eof=True)]


def test_splits_in_one_pass(tmp_path):
    bam = tmp_path / "run.bam"
    make_ubam(bam, ["r1", "r2", "r3", "r4"])
    (tmp_path / "a.txt").write_text("r1\nr3\n")
    (tmp_path / "b.txt").write_text("r2\n")
    specs = [
        f"a={tmp_path / 'a.txt'}={tmp_path / 'out' / 'a.bam'}",
        f"b={tmp_path / 'b.txt'}={tmp_path / 'out' / 'b.bam'}",
    ]
    routes, outputs = split.load_routes(specs)
    counts = split.split(bam, routes, outputs, threads=1)
    assert counts == {"a": 2, "b": 1}
    assert names_in(outputs["a"]) == ["r1", "r3"]
    assert names_in(outputs["b"]) == ["r2"]


def test_bad_spec_exits():
    with pytest.raises(SystemExit):
        split.load_routes(["no-equals"])
