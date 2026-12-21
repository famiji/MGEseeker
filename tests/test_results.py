"""Integration tests for mgeseeker.results unified table aggregation."""

import json
from pathlib import Path

from mgeseeker.results import aggregate_batch_outputs, clean_genome_name, collect_genome_results


def test_clean_genome_name() -> None:
    assert clean_genome_name("/a/b/GCA_0001.fna.gz") == "GCA_0001"
    assert clean_genome_name("sample.fasta") == "sample"
    assert clean_genome_name("sample.fa.gz") == "sample"


def test_collect_and_aggregate(tmp_path: Path) -> None:
    gdir = tmp_path / "g1"
    (gdir / "ice_out").mkdir(parents=True)
    (gdir / "phispy_out").mkdir()
    (gdir / "inf_out" / "res").mkdir(parents=True)
    (gdir / "tn3_out").mkdir()

    (gdir / "timings.tsv").write_text(
        "\n".join(
            [
                "ice\t1.0\t0",
                "phispy\t2.0\t0",
                "isfinder\t0.5\t0",
                "integron\t1.2\t0",
                "pulse\t3.0\t0",
                "tn3\t0.8\t0",
                "comptn\t0.1\t0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (gdir / "isfinder.tsv").write_text(
        "#FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tC\tM\tG\t%C\t%I\tDB\tACC\tP\tFAM\n"
        "g\tc1\t100\t900\t+\tIS1R\tx\tx\t0\t100\t99\tisfinder\tJ01\tIS\tIS1\n",
        encoding="utf-8",
    )
    (gdir / "comp_tn.tsv").write_text(
        "genome\tcontig\tIS_family\tIS_strand\tleft_gene\tleft_start\tleft_end\tright_gene\tright_start\tright_end\tgap_bp\tspan_bp\n",
        encoding="utf-8",
    )
    (gdir / "plasmid_typing.tsv").write_text(
        "#FILE\tPLASMID\tACCESSION\tHOST\tLENGTH\t%BREADTH\t%IDENTITY\tCONTIGS\tCONTIG_NAMES\tTOPOLOGY\tSPECIES\tCOUNTRY\tECOSYSTEM\tDESCRIPTION\tplsdb_rep_type\tplsdb_mobility\tplsdb_type\n"
        "g\tpX\tNZ_1\t\t50000\t90.0\t99.9\t1\tc2\tcircular\t\t\t\t\tIncX3\tconjugative\tAA038\n",
        encoding="utf-8",
    )
    (gdir / "ice_out" / "ICE_details.tsv").write_text(
        "Replicon\tStart\tEnd\tType\tName\n",
        encoding="utf-8",
    )
    (gdir / "phispy_out" / "prophage_coordinates.tsv").write_text(
        "pp1\tc1\t1000\t5000\n",
        encoding="utf-8",
    )
    (gdir / "inf_out" / "res" / "genome.integrons").write_text(
        "# integron_finder 2.0.6\n"
        "ID_integron\tID_replicon\telement\tpos_beg\tpos_end\tstrand\tevalue\ttype_elt\tannotation\tmodel\ttype\tdefault\tdistance_2attC\tconsidered_topology\tintegron_class\n"
        "integron_01\tc3\tintI\t10\t1000\t1\t1e-20\tprotein\tintI\tm\tcomplete\tNo\tNA\tlin\tclass1\n"
        "integron_01\tc3\tattI1\t1001\t1060\t1\tNA\tattI\tattI_1\tNA\tcomplete\tNo\tNA\tlin\tclass1\n",
        encoding="utf-8",
    )
    (gdir / "tn3_out" / "genome.txt").write_text(
        "QUERY: c4 desc\n*Candidate 1*\n",
        encoding="utf-8",
    )

    status, rows = collect_genome_results(gdir, "g1")
    assert status == {
        "done": True,
        "ICE": 0,
        "phage": 1,
        "IS": 1,
        "integron": 1,
        "plasmid": 1,
        "Tn3": 1,
        "comp_Tn": 0,
    }
    assert len(rows) == 5
    assert (gdir / "mges.tsv").is_file()
    assert json.loads((gdir / "STATUS.json").read_text(encoding="utf-8"))["integron"] == 1

    aggregate_batch_outputs(tmp_path)
    summary = (tmp_path / "summary.tsv").read_text(encoding="utf-8")
    assert "g1\t0\t1\t1\t1\t1\t1\t0" in summary
    mges_all = (tmp_path / "mges_all.tsv").read_text(encoding="utf-8")
    assert "AA038" in mges_all
    assert "class1" in mges_all
