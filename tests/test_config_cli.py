"""Integration tests for mgeseeker.config and mgeseeker.cli."""

from pathlib import Path

from mgeseeker.batch import load_genome_list
from mgeseeker.cli import build_parser
from mgeseeker.config import MGEConfig


def test_config_env_overrides(tmp_path: Path) -> None:
    cfg = MGEConfig.from_env(
        {
            "MGE_ROOT": str(tmp_path / "repo"),
            "MGE_BASE": str(tmp_path / "base"),
            "MGE_DATA": str(tmp_path / "data"),
        }
    )
    assert cfg.data_dir == (tmp_path / "data").resolve()
    assert cfg.pulse_bin == (tmp_path / "base").resolve() / "pulse" / "pulse"
    assert cfg.fuse_bin == (tmp_path / "base").resolve() / "fuse" / "fuse"
    assert cfg.plsdb_typing_db == (tmp_path / "data").resolve() / "plsdb2025_meta" / "plsdb_typing.sqlite"
    tool_env = cfg.tool_env({})
    assert tool_env["OMP_NUM_THREADS"] == "1"


def test_cli_parses_subcommands() -> None:
    ap = build_parser()
    assert ap.parse_args(["run", "-i", "a.fna.gz", "-o", "out"]).command == "run"
    assert ap.parse_args(["batch", "-l", "list.txt", "-o", "out", "-j", "4"]).jobs == 4
    assert ap.parse_args(["check"]).command == "check"
    assert ap.parse_args(["db", "--china"]).china is True


def test_load_genome_list_rejects_duplicates(tmp_path: Path) -> None:
    lp = tmp_path / "list.txt"
    lp.write_text("/a/x.fna.gz\n/b/x.fna.gz\n", encoding="utf-8")
    try:
        load_genome_list(lp)
    except ValueError as exc:
        assert "duplicate" in str(exc)
    else:
        raise AssertionError("expected duplicate genome name ValueError")
