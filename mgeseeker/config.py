"""Central configuration and path resolution for MGEseeker."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path


def _repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


@dataclass(frozen=True)
class MGEConfig:
    mge_root: Path
    base_dir: Path
    mamba_root: Path
    data_dir: Path
    pulse_bin: Path
    pulse_db: Path
    fuse_bin: Path
    fuse_db: Path
    plsdb_meta_dir: Path
    plsdb_typing_db: Path
    phispy_rf_model: Path
    pvog_db: Path
    tn3_ta_finder: Path
    integron_annot_parser: Path
    icefinder_src: Path

    @classmethod
    def from_env(cls, env: dict[str, str] | None = None) -> "MGEConfig":
        e = os.environ if env is None else env
        mge_root = Path(e.get("MGE_ROOT") or _repo_root()).expanduser().resolve()
        base_dir = Path(e.get("MGE_BASE") or mge_root.parent).expanduser().resolve()
        mamba_root = Path(e.get("MGE_MAMBA") or (base_dir / "micromamba")).expanduser().resolve()
        data_dir = Path(e.get("MGE_DATA") or (base_dir / "mge_data")).expanduser().resolve()
        pulse_bin = Path(e.get("PULSE_BIN") or (base_dir / "pulse" / "pulse")).expanduser()
        pulse_db = Path(e.get("PULSE_DB") or (data_dir / "pulse_db")).expanduser()
        fuse_bin = Path(e.get("FUSE_BIN") or (base_dir / "fuse" / "fuse")).expanduser()
        fuse_db = Path(e.get("FUSE_DB") or (data_dir / "fuse_db")).expanduser()
        plsdb_meta_dir = Path(e.get("PLSDB_META_DIR") or (data_dir / "plsdb2025_meta")).expanduser()
        plsdb_typing_db = Path(
            e.get("PLSDB_TYPING_DB") or (plsdb_meta_dir / "plsdb_typing.sqlite")
        ).expanduser()
        phispy_rf_model = Path(
            e.get("PHISPY_RF_MODEL") or (data_dir / "models" / "phispy_rf500_seed42.joblib")
        ).expanduser()
        pvog_db = Path(e.get("PVOG_DB") or (data_dir / "pvog" / "pvog_consensus.dmnd")).expanduser()
        tn3_ta_finder = Path(
            e.get("TN3_TA_FINDER") or (mge_root / "tnfinders" / "tn3-ta-finder" / "Tn3+TA_finder.py")
        ).expanduser()
        integron_annot_parser = mge_root / "scripts" / "integron_annot_parser.py"
        icefinder_src = mge_root / "icefinder-opt" / "src"
        return cls(
            mge_root=mge_root,
            base_dir=base_dir,
            mamba_root=mamba_root,
            data_dir=data_dir,
            pulse_bin=pulse_bin,
            pulse_db=pulse_db,
            fuse_bin=fuse_bin,
            fuse_db=fuse_db,
            plsdb_meta_dir=plsdb_meta_dir,
            plsdb_typing_db=plsdb_typing_db,
            phispy_rf_model=phispy_rf_model,
            pvog_db=pvog_db,
            tn3_ta_finder=tn3_ta_finder,
            integron_annot_parser=integron_annot_parser,
            icefinder_src=icefinder_src,
        )

    def tool_env(self, base_env: dict[str, str] | None = None) -> dict[str, str]:
        env = dict(os.environ if base_env is None else base_env)
        extra_bins = [
            str(self.mamba_root / "envs" / "mge" / "bin"),
            str(self.pulse_bin.parent),
            str(self.fuse_bin.parent),
        ]
        existing = env.get("PATH", "")
        env["PATH"] = ":".join(extra_bins + ([existing] if existing else []))
        env["PYTHONPATH"] = str(self.icefinder_src)
        env["PHISPY_RF_MODEL"] = str(self.phispy_rf_model)
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"
        env["NUMEXPR_NUM_THREADS"] = "1"
        return env
