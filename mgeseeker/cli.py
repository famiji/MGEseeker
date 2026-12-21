"""Unified command-line interface for MGEseeker."""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__
from .batch import run_batch
from .config import MGEConfig
from .runner import run_pipeline
from .setup_tools import apply_patches, check_installation, fetch_db


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="mgeseeker",
        description="MGEseeker: bacterial mobile genetic element detection pipeline",
    )
    ap.add_argument("--version", action="version", version=f"mgeseeker {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="Run MGEseeker on one genome assembly (.fna.gz or .fna)")
    p_run.add_argument("-i", "--input", required=True, help="Input genome FASTA (.fna.gz / .fna)")
    p_run.add_argument("-o", "--outdir", required=True, help="Output work directory")
    p_run.add_argument("--skip-phispy", action="store_true", help="Skip PhiSpy prophage step")
    p_run.add_argument("--keep-intermediates", action="store_true", help="Keep large intermediate files")

    p_batch = sub.add_parser("batch", help="Run MGEseeker on a list of genomes (resumable)")
    p_batch.add_argument("-l", "--list", required=True, help="Text file with one genome path per line")
    p_batch.add_argument("-o", "--outdir", required=True, help="Batch output directory")
    p_batch.add_argument("-j", "--jobs", type=int, default=1, help="Concurrent genomes [1]")
    p_batch.add_argument("--skip-phispy", action="store_true", help="Skip PhiSpy prophage step")
    p_batch.add_argument("--keep-intermediates", action="store_true", help="Keep large intermediate files")

    sub.add_parser("check", help="Check required tools, Pulse binary and databases")
    sub.add_parser("patch", help="Apply bundled patches to micromamba environments")

    p_db = sub.add_parser("db", help="Download/build Pulse PLSDB, pVOG and ISfinder databases")
    p_db.add_argument("--china", action="store_true", help="Use ScienceDB mirror for PLSDB")
    p_db.add_argument("--segs", type=int, default=5, help="Parallel segments for Pulse --getdb [5]")

    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    cfg = MGEConfig.from_env()

    if args.command == "run":
        status = run_pipeline(
            args.input,
            args.outdir,
            cfg,
            skip_phispy=args.skip_phispy,
            keep_intermediates=args.keep_intermediates,
        )
        print(json.dumps(status, ensure_ascii=False))
        return 1 if ("FAILED" in status.values() or "error" in status) else 0

    if args.command == "batch":
        return run_batch(
            args.list,
            args.outdir,
            jobs=args.jobs,
            cfg=cfg,
            skip_phispy=args.skip_phispy,
            keep_intermediates=args.keep_intermediates,
        )

    if args.command == "check":
        ok, lines = check_installation(cfg)
        for line in lines:
            print(line)
        return 0 if ok else 1

    if args.command == "patch":
        return apply_patches(cfg)

    if args.command == "db":
        return fetch_db(cfg, china=args.china, segs=args.segs)

    return 2


if __name__ == "__main__":
    sys.exit(main())
