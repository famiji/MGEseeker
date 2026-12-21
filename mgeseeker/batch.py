"""Concurrent, resumable batch runner for MGEseeker."""

from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .config import MGEConfig
from .results import aggregate_batch_outputs, clean_genome_name
from .runner import run_pipeline


def _is_clean_done(workdir: Path) -> bool:
    status_path = workdir / "STATUS.json"
    if not status_path.is_file():
        return False
    try:
        d = json.loads(status_path.read_text(encoding="utf-8"))
    except Exception:
        return False
    if d.get("done") is not True or "error" in d:
        return False
    return "FAILED" not in d.values()


def load_genome_list(list_path: Path) -> list[tuple[str, Path]]:
    items: list[tuple[str, Path]] = []
    seen: set[str] = set()
    for lineno, raw in enumerate(list_path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        name = clean_genome_name(line)
        if not name or name in {".", ".."}:
            raise ValueError(f"invalid genome name on line {lineno}: {line!r}")
        if name in seen:
            raise ValueError(f"duplicate genome name: {name}")
        seen.add(name)
        items.append((name, Path(line)))
    return items


def run_batch(
    list_path: str | Path,
    outdir: str | Path,
    jobs: int = 1,
    cfg: MGEConfig | None = None,
    *,
    skip_phispy: bool = False,
    keep_intermediates: bool = False,
) -> int:
    if jobs < 1:
        raise ValueError(f"jobs must be >= 1, got {jobs}")
    cfg = cfg or MGEConfig.from_env()
    lp = Path(list_path).expanduser().resolve()
    out = Path(outdir).expanduser().resolve()
    items = load_genome_list(lp)

    out.mkdir(parents=True, exist_ok=True)
    batch_done = out / "BATCH_DONE"
    if batch_done.exists():
        batch_done.unlink()

    failed = 0
    todo: list[tuple[str, Path]] = []
    for name, gpath in items:
        if _is_clean_done(out / name):
            continue
        todo.append((name, gpath))

    if todo:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futs = {
                pool.submit(
                    run_pipeline,
                    gpath,
                    out / name,
                    cfg,
                    skip_phispy=skip_phispy,
                    keep_intermediates=keep_intermediates,
                ): name
                for name, gpath in todo
            }
            for fut in as_completed(futs):
                name = futs[fut]
                try:
                    status = fut.result()
                    if "FAILED" in status.values() or "error" in status:
                        print(f"[batch] partial failure: {name} -> {status}", file=sys.stderr)
                        failed += 1
                except Exception as exc:
                    print(f"[batch] failed: {name} -> {exc}", file=sys.stderr)
                    failed += 1

    aggregate_batch_outputs(out)
    if failed == 0:
        batch_done.write_text("", encoding="utf-8")
        return 0
    print(f"[batch] completed with {failed} failed genome(s); BATCH_DONE not written", file=sys.stderr)
    return 1
