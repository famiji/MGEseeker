"""Integration tests for mgeseeker.composite_tn."""

from pathlib import Path

from mgeseeker.composite_tn import find_composite_transposons


def test_pairs_same_family_same_strand(tmp_path: Path) -> None:
    isfinder = tmp_path / "isfinder.tsv"
    isfinder.write_text(
        "\n".join(
            [
                "#FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%CV\t%ID\tDB\tACC\tPROD\tRES",
                "g\tc1\t1000\t2000\t+\tISA\tx\tx\t0\t100\t100\tisfinder\tA\tIS\tIS1",
                "g\tc1\t7000\t8000\t+\tISB\tx\tx\t0\t100\t100\tisfinder\tB\tIS\tIS1",
                "g\tc1\t20000\t21000\t-\tISC\tx\tx\t0\t100\t100\tisfinder\tC\tIS\tIS1",
                "g\tc1\t50000\t51000\t+\tISD\tx\tx\t0\t100\t100\tisfinder\tD\tIS\tIS5",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    out = tmp_path / "comp_tn.tsv"
    rows = find_composite_transposons(isfinder, genome="sample1", out_path=out)
    assert len(rows) == 1
    assert rows[0]["genome"] == "sample1"
    assert rows[0]["IS_family"] == "IS1"
    assert rows[0]["gap_bp"] == 5000
    assert rows[0]["span_bp"] == 7000
    text = out.read_text(encoding="utf-8")
    assert "ISA\t1000\t2000\tISB\t7000\t8000" in text
