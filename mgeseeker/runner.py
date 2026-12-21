"""Single-genome pipeline orchestration."""

from __future__ import annotations

import gzip
import shutil
import subprocess
import time
from pathlib import Path

from .config import MGEConfig
from .results import clean_genome_name, collect_genome_results, write_status


def _decompress_genome(src: Path, dst: Path) -> None:
    if src.suffix == ".gz":
        with gzip.open(src, "rb") as fin, open(dst, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    else:
        shutil.copyfile(src, dst)


def _run_step(
    name: str,
    cmd: list[str],
    *,
    cwd: Path,
    env: dict[str, str],
    timeout_s: int,
    timings_path: Path,
    stdout_path: Path | None = None,
    stderr_path: Path | None = None,
) -> int:
    start = time.monotonic()
    log_path = cwd / f"{name}.log"
    out_fh = open(stdout_path or log_path, "wb")
    err_fh = open(stderr_path, "wb") if stderr_path else out_fh
    try:
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(cwd),
                env=env,
                stdout=out_fh,
                stderr=err_fh,
                timeout=timeout_s,
                check=False,
            )
            code = proc.returncode
        except subprocess.TimeoutExpired:
            code = 124
        except FileNotFoundError:
            err_fh.write(f"command not found: {cmd[0]}\n".encode("utf-8"))
            code = 127
    finally:
        if stderr_path and err_fh is not out_fh:
            err_fh.close()
        out_fh.close()
    elapsed = time.monotonic() - start
    with open(timings_path, "a", encoding="utf-8") as fh:
        fh.write(f"{name}\t{elapsed:.1f}\t{code}\n")
    return code


def run_pipeline(
    genome_path: str | Path,
    workdir: str | Path,
    cfg: MGEConfig | None = None,
    *,
    skip_phispy: bool = False,
    keep_intermediates: bool = False,
) -> dict:
    cfg = cfg or MGEConfig.from_env()
    genome = Path(genome_path).expanduser().resolve()
    work = Path(workdir).expanduser().resolve()
    if not genome.is_file():
        raise FileNotFoundError(f"genome not found: {genome}")
    if work == Path("/"):
        raise ValueError("workdir must not be /")

    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)

    status_path = work / "STATUS.json"
    timings_path = work / "timings.tsv"
    timings_path.write_text("", encoding="utf-8")
    write_status(status_path, {"done": False, "stage": "start"})

    fna = work / "genome.fna"
    try:
        _decompress_genome(genome, fna)
    except Exception as exc:
        write_status(status_path, {"done": True, "error": f"decompress: {exc}"})
        raise

    env = cfg.tool_env()
    scripts_dir = cfg.mge_root / "scripts"
    genome_name = clean_genome_name(genome)

    write_status(status_path, {"done": False, "stage": "annotate"})
    _run_step(
        "prodigal",
        [
            "prodigal",
            "-i",
            "genome.fna",
            "-p",
            "single",
            "-g",
            "11",
            "-f",
            "gff",
            "-o",
            "anno.gff",
            "-a",
            "anno.faa",
            "-d",
            "anno.ffn",
            "-q",
        ],
        cwd=work,
        env=env,
        timeout_s=300,
        timings_path=timings_path,
    )
    _run_step(
        "aragorn",
        ["aragorn", "-o", "anno.tbl", "genome.fna"],
        cwd=work,
        env=env,
        timeout_s=300,
        timings_path=timings_path,
    )
    pvog_cmd = [
        "bash",
        "-c",
        (
            f'diamond blastp --query anno.faa --db "{cfg.pvog_db}" '
            "--evalue 1e-5 --threads 1 --max-target-seqs 1 --quiet "
            "--outfmt 6 qseqid sseqid evalue bitscore > pvog_hits.tsv "
            f'&& python3 "{scripts_dir / "pvog_annot.py"}" anno.faa pvog_hits.tsv pvog_products.tsv'
        ),
    ]
    _run_step("pvog", pvog_cmd, cwd=work, env=env, timeout_s=120, timings_path=timings_path)
    _run_step(
        "gbk",
        [
            "python3",
            str(scripts_dir / "fna2gbk.py"),
            "--fna",
            "genome.fna",
            "--gff",
            "anno.gff",
            "--trna",
            "anno.tbl",
            "--out",
            "genome.gbk",
            "--products",
            "pvog_products.tsv",
        ],
        cwd=work,
        env=env,
        timeout_s=300,
        timings_path=timings_path,
    )

    write_status(status_path, {"done": False, "stage": "pulse"})
    _run_step(
        "pulse",
        [str(cfg.pulse_bin), "-datadir", str(cfg.pulse_db), "-threads", "1", "genome.fna"],
        cwd=work,
        env=env,
        timeout_s=900,
        timings_path=timings_path,
        stdout_path=work / "pulse.tsv",
        stderr_path=work / "pulse.err",
    )

    write_status(status_path, {"done": False, "stage": "plasmid_typing"})
    _run_step(
        "plasmid_typing",
        [
            "python3",
            str(scripts_dir / "annotate_pulse_plsdb.py"),
            "--pulse",
            "pulse.tsv",
            "--out",
            "plasmid_typing.tsv",
            "--db",
            str(cfg.plsdb_typing_db),
        ],
        cwd=work,
        env=env,
        timeout_s=60,
        timings_path=timings_path,
    )

    write_status(status_path, {"done": False, "stage": "icefinder"})
    _run_step(
        "ice",
        ["python3", "-m", "icefinder_opt.cli", "assembly", "-i", "genome.fna", "-o", "ice_out", "-t", "1"],
        cwd=work,
        env=env,
        timeout_s=600,
        timings_path=timings_path,
    )

    if not skip_phispy:
        write_status(status_path, {"done": False, "stage": "phispy"})
        _run_step(
            "phispy",
            [
                "python3",
                str(scripts_dir / "phispy_cached.py"),
                "--threads",
                "2",
                "--output_dir",
                "phispy_out",
                "genome.gbk",
            ],
            cwd=work,
            env=env,
            timeout_s=900,
            timings_path=timings_path,
        )

    write_status(status_path, {"done": False, "stage": "isfinder"})
    _run_step(
        "isfinder",
        [
            str(cfg.fuse_bin),
            "--datadir",
            str(cfg.fuse_db),
            "--db",
            "isfinder",
            "--minid",
            "80",
            "--mincov",
            "80",
            "--quiet",
            "genome.fna",
        ],
        cwd=work,
        env=env,
        timeout_s=300,
        timings_path=timings_path,
        stdout_path=work / "isfinder.tsv",
        stderr_path=work / "isfinder.err",
    )

    write_status(status_path, {"done": False, "stage": "integron"})
    _run_step(
        "integron",
        [
            "integron_finder",
            "--local-max",
            "--promoter-attI",
            "--cpu",
            "1",
            "--outdir",
            "inf_out",
            "--prot-file",
            "anno.faa",
            "--annot-parser",
            str(cfg.integron_annot_parser),
            "genome.fna",
        ],
        cwd=work,
        env=env,
        timeout_s=900,
        timings_path=timings_path,
    )

    write_status(status_path, {"done": False, "stage": "tn3"})
    _run_step(
        "tn3",
        ["python3", str(cfg.tn3_ta_finder), "-f", "genome.fna", "-o", "tn3_out", "-t", "1"],
        cwd=work,
        env=env,
        timeout_s=600,
        timings_path=timings_path,
    )

    write_status(status_path, {"done": False, "stage": "comptn"})
    _run_step(
        "comptn",
        [
            "python3",
            str(scripts_dir / "composite_transposon.py"),
            "--isfinder",
            "isfinder.tsv",
            "--genome",
            genome_name,
            "-o",
            "comp_tn.tsv",
        ],
        cwd=work,
        env=env,
        timeout_s=300,
        timings_path=timings_path,
    )

    status, _ = collect_genome_results(work, genome_name)
    if skip_phispy:
        status["phage"] = "SKIPPED"
        write_status(status_path, status)

    if not keep_intermediates:
        for rel in (
            "genome.fna",
            "anno.gff",
            "anno.faa",
            "anno.ffn",
            "anno.tbl",
            "genome.gbk",
            "phispy_out/genome.gbk",
            "tn3_out/tblastn",
            "tn3_out/tmp",
        ):
            p = work / rel
            if p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
            elif p.exists():
                p.unlink(missing_ok=True)

    return status
