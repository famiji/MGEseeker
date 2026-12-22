"""Environment checks and database/setup helpers for MGEseeker."""

from __future__ import annotations

import shutil
import subprocess

from .config import MGEConfig

REQUIRED_TOOLS = [
    "prodigal",
    "aragorn",
    "diamond",
    "hmmemit",
    "integron_finder",
    "blastn",
    "blastx",
    "makeblastdb",
    "mash",
]


def check_installation(cfg: MGEConfig | None = None) -> tuple[bool, list[str]]:
    cfg = cfg or MGEConfig.from_env()
    env = cfg.tool_env()
    path = env.get("PATH", "")
    messages: list[str] = []
    ok = True

    for tool in REQUIRED_TOOLS:
        found = shutil.which(tool, path=path)
        if found:
            messages.append(f"[OK]   tool {tool}: {found}")
        else:
            messages.append(f"[MISS] tool {tool}")
            ok = False

    for label, p in [
        ("pulse binary", cfg.pulse_bin),
        ("fuse binary", cfg.fuse_bin),
    ]:
        if p.is_file():
            messages.append(f"[OK]   {label}: {p}")
        else:
            messages.append(f"[MISS] {label}: {p}")
            ok = False

    for label, p in [
        ("pVOG db", cfg.pvog_db),
        ("ISfinder db (fuse)", cfg.fuse_db / "isfinder" / "sequences"),
        ("Pulse/PLSDB sketch", cfg.pulse_db / "plsdb" / "sequences.msh"),
        ("PLSDB typing sqlite", cfg.plsdb_typing_db),
        ("Tn3+TA_finder", cfg.tn3_ta_finder),
        ("PhiSpy RF model (optional, auto-trained)", cfg.phispy_rf_model),
    ]:
        if p.exists():
            messages.append(f"[OK]   {label}: {p}")
        else:
            tag = "[INFO]" if "optional" in label else "[MISS]"
            messages.append(f"{tag} {label}: {p}")
            if "optional" not in label:
                ok = False

    return ok, messages


def apply_patches(cfg: MGEConfig | None = None) -> int:
    cfg = cfg or MGEConfig.from_env()
    script = cfg.mge_root / "envs" / "post_install.sh"
    env = cfg.tool_env()
    env["MGE_BASE"] = str(cfg.base_dir)
    env["MGE_MAMBA"] = str(cfg.mamba_root)
    return subprocess.run(["bash", str(script)], env=env, check=False).returncode


def fetch_db(cfg: MGEConfig | None = None, *, china: bool = False, segs: int = 5) -> int:
    cfg = cfg or MGEConfig.from_env()
    env = cfg.tool_env()
    cfg.data_dir.mkdir(parents=True, exist_ok=True)
    for sub in ("models", "pvog", "plsdb2025_meta", "pulse_db"):
        (cfg.data_dir / sub).mkdir(parents=True, exist_ok=True)

    pulse_cmd = [str(cfg.pulse_bin), "--getdb", "--segs", str(segs), "-datadir", str(cfg.pulse_db)]
    if china:
        pulse_cmd.append("--china")
    if subprocess.run(pulse_cmd, env=env, check=False).returncode != 0:
        return 1

    # Remove the 7 GB raw PLSDB FASTA once the BLAST index is present.
    plsdb_dir = cfg.pulse_db / "plsdb"
    raw_fasta = plsdb_dir / "sequences.fasta"
    if raw_fasta.is_file() and (plsdb_dir / "sequences.nin").is_file():
        raw_fasta.unlink(missing_ok=True)

    scripts = cfg.mge_root / "scripts"
    for sh in ("build_pvog_db.sh", "build_isfinder_db.sh"):
        if subprocess.run(["bash", str(scripts / sh)], env=env, check=False).returncode != 0:
            return 1
    return 0
