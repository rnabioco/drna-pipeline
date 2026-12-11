"""select_demux_reads.py: routing reads to samples from an escpod classifications CSV."""

import pytest
import select_demux_reads as sel

HEADER = (
    "read_id,barcode,confidence,crf_logp,crf_margin,crf_best,mean_logpost,adapter_end\n"
)


def write_csv(path, rows):
    lines = [HEADER]
    for rid, bc, margin in rows:
        lines.append(f"{rid},{bc},0.5,-1.0,{margin},{bc},-0.1,3000\n")
    path.write_text("".join(lines))
    return str(path)


def test_routes_by_code_and_ignores_unclaimed(tmp_path):
    csv = write_csv(
        tmp_path / "c.csv",
        [
            ("r1", "ldx01", 4.0),
            ("r2", "ldx02", 4.0),
            ("r3", "ldx05", 4.0),
            ("r4", "unclassified", ""),
        ],
    )
    got = sel.select_reads(csv, {"a": "ldx01", "b": "ldx02"})
    assert got == {"a": {"r1"}, "b": {"r2"}}


def test_gate_drops_low_margin_and_missing_margin(tmp_path):
    csv = write_csv(
        tmp_path / "c.csv",
        [("r1", "ldx01", 4.0), ("r2", "ldx01", 0.5), ("r3", "ldx01", "")],
    )
    assert sel.select_reads(csv, {"a": "ldx01"}, gate=1.0) == {"a": {"r1"}}


def test_gate_without_margin_column_is_an_error(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text("read_id,barcode\nr1,ldx01\n")
    with pytest.raises(sel.SelectionError, match="ref-scores"):
        sel.select_reads(str(p), {"a": "ldx01"}, gate=1.0)


def test_rejects_non_classifications_csv(tmp_path):
    p = tmp_path / "c.csv"
    p.write_text("foo,bar\n1,2\n")
    with pytest.raises(sel.SelectionError, match="read_id"):
        sel.select_reads(str(p), {"a": "ldx01"})


def test_two_samples_may_not_share_a_barcode():
    with pytest.raises(sel.SelectionError, match="share barcode"):
        sel.parse_samples(["a=ldx01", "b=ldx01"])


@pytest.mark.parametrize("bad", ["a", "=ldx01", "a="])
def test_bad_sample_spec(bad):
    with pytest.raises(sel.SelectionError):
        sel.parse_samples([bad])


def test_split_children_inherit_parent(tmp_path):
    parents = tmp_path / "p.tsv"
    parents.write_text("c1\tr1\nc2\tr1\nc3\tother\n")
    assigned = {"a": {"r1"}, "b": {"r2"}}
    added = sel.add_split_children(assigned, str(parents))
    assert assigned == {"a": {"r1", "c1", "c2"}, "b": {"r2"}}
    assert added == {"a": 2}


def test_main_writes_ids_and_fails_on_empty_sample(tmp_path):
    csv = write_csv(tmp_path / "c.csv", [("r1", "ldx01", 4.0)])
    out = tmp_path / "ids.txt"
    with pytest.raises(SystemExit) as exc:
        sel.main(
            [
                "--classifications",
                csv,
                "--sample",
                "a=ldx01",
                "--sample",
                "b=ldx02",
                "--output",
                str(out),
            ]
        )
    assert "b" in str(exc.value)
    assert out.read_text() == "r1\n"
