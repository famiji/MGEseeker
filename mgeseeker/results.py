"""Unified MGE result parsing and aggregation (STATUS.json, mges.tsv, summary.tsv)."""

from __future__ import annotations

import csv
import json
import os
import re
from pathlib import Path

MGE_COLUMNS = [
    "genome",
    "mge_type",
    "contig",
    "start",
    "end",
    "strand",
    "length_bp",
    "name",
    "subtype",
    "source_tool",
    "extra",
]

SUMMARY_COLUMNS = ["genome", "ICE", "phage", "IS", "integron", "plasmid", "Tn3", "comp_Tn"]


def _atomic_write_text(path: Path, text: str) -> None:
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def write_status(path: Path, payload: dict) -> None:
    _atomic_write_text(path, json.dumps(payload, ensure_ascii=False) + "\n")


def parse_timings(path: Path) -> dict[str, tuple[float, int]]:
    out: dict[str, tuple[float, int]] = {}
    if not path.is_file():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        try:
            out[parts[0]] = (float(parts[1]), int(parts[2]))
        except ValueError:
            continue
    return out


def _read_isfinder_rows(workdir: Path, genome: str) -> list[dict]:
    path = workdir / "isfinder.tsv"
    rows: list[dict] = []
    if not path.is_file():
        return rows
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 6:
            continue
        start, end = int(f[2]), int(f[3])
        family = f[14] if len(f) > 14 else ""
        acc = f[12] if len(f) > 12 else ""
        cov = f[9] if len(f) > 9 else ""
        ident = f[10] if len(f) > 10 else ""
        rows.append(
            {
                "genome": genome,
                "mge_type": "IS",
                "contig": f[1],
                "start": start,
                "end": end,
                "strand": f[4],
                "length_bp": abs(end - start) + 1,
                "name": f[5],
                "subtype": family,
                "source_tool": "fuse+ISfinder",
                "extra": f"accession={acc};coverage={cov};identity={ident}",
            }
        )
    return rows


def _read_comptn_rows(workdir: Path, genome: str) -> list[dict]:
    path = workdir / "comp_tn.tsv"
    rows: list[dict] = []
    if not path.is_file():
        return rows
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            start, end = int(r["left_start"]), int(r["right_end"])
            rows.append(
                {
                    "genome": genome,
                    "mge_type": "comp_Tn",
                    "contig": r["contig"],
                    "start": start,
                    "end": end,
                    "strand": r["IS_strand"],
                    "length_bp": int(r["span_bp"]),
                    "name": f"{r['left_gene']}|{r['right_gene']}",
                    "subtype": r["IS_family"],
                    "source_tool": "composite_tn",
                    "extra": f"gap_bp={r['gap_bp']}",
                }
            )
    return rows


def _read_plasmid_rows(workdir: Path, genome: str) -> list[dict]:
    path = workdir / "plasmid_typing.tsv"
    if not path.is_file():
        path = workdir / "pulse.tsv"
    rows: list[dict] = []
    if not path.is_file():
        return rows
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            acc = r.get("ACCESSION", "")
            if not acc and not r.get("PLASMID"):
                continue
            rows.append(
                {
                    "genome": genome,
                    "mge_type": "plasmid",
                    "contig": r.get("CONTIG_NAMES", ""),
                    "start": "",
                    "end": "",
                    "strand": "",
                    "length_bp": r.get("LENGTH", ""),
                    "name": r.get("PLASMID") or acc,
                    "subtype": r.get("plsdb_type", ""),
                    "source_tool": "pulse+PLSDB",
                    "extra": (
                        f"accession={acc};breadth={r.get('%BREADTH', '')};"
                        f"identity={r.get('%IDENTITY', '')};"
                        f"rep_type={r.get('plsdb_rep_type', '')};"
                        f"mobility={r.get('plsdb_mobility', '')}"
                    ),
                }
            )
    return rows


def _read_ice_rows(workdir: Path, genome: str) -> list[dict]:
    path = workdir / "ice_out" / "ICE_details.tsv"
    rows: list[dict] = []
    if not path.is_file():
        return rows
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            contig = r.get("Replicon") or r.get("contig") or r.get("SeqID") or ""
            start = r.get("Start") or r.get("start") or ""
            end = r.get("End") or r.get("end") or ""
            subtype = r.get("Type") or r.get("type") or ""
            name = r.get("Name") or r.get("ID") or subtype or "ICE"
            rows.append(
                {
                    "genome": genome,
                    "mge_type": "ICE",
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "strand": r.get("Strand", ""),
                    "length_bp": r.get("Length", ""),
                    "name": name,
                    "subtype": subtype,
                    "source_tool": "icefinder-opt",
                    "extra": "",
                }
            )
    return rows


def _read_phage_rows(workdir: Path, genome: str) -> list[dict]:
    path = workdir / "phispy_out" / "prophage_coordinates.tsv"
    rows: list[dict] = []
    if not path.is_file():
        return rows
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 4:
            continue
        try:
            start, end = int(f[2]), int(f[3])
            length = abs(end - start) + 1
        except ValueError:
            start, end, length = f[2], f[3], ""
        rows.append(
            {
                "genome": genome,
                "mge_type": "phage",
                "contig": f[1],
                "start": start,
                "end": end,
                "strand": "",
                "length_bp": length,
                "name": f[0],
                "subtype": "prophage",
                "source_tool": "PhiSpy",
                "extra": "",
            }
        )
    return rows


def _read_integron_rows(workdir: Path, genome: str) -> tuple[list[dict], int]:
    rows: list[dict] = []
    seen_ids: set[str] = set()
    inf_dir = workdir / "inf_out"
    if not inf_dir.is_dir():
        return rows, 0
    for path in sorted(inf_dir.rglob("*.integrons")):
        by_id: dict[str, dict] = {}
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith("#") or not line.strip():
                continue
            f = line.split("\t")
            if f[0] == "ID_integron" or not f[0]:
                continue
            iid = f[0]
            seen_ids.add(iid)
            contig = f[1] if len(f) > 1 else ""
            try:
                pos_beg, pos_end = int(f[3]), int(f[4])
            except (IndexError, ValueError):
                continue
            itype = f[10] if len(f) > 10 else ""
            iclass = f[14] if len(f) > 14 else "unknown"
            cur = by_id.get(iid)
            if cur is None:
                by_id[iid] = {
                    "contig": contig,
                    "start": pos_beg,
                    "end": pos_end,
                    "type": itype,
                    "integron_class": iclass,
                }
            else:
                cur["start"] = min(cur["start"], pos_beg)
                cur["end"] = max(cur["end"], pos_end)
        for iid, info in by_id.items():
            rows.append(
                {
                    "genome": genome,
                    "mge_type": "integron",
                    "contig": info["contig"],
                    "start": info["start"],
                    "end": info["end"],
                    "strand": "",
                    "length_bp": abs(info["end"] - info["start"]) + 1,
                    "name": iid,
                    "subtype": info["integron_class"],
                    "source_tool": "IntegronFinder",
                    "extra": f"type={info['type']}",
                }
            )
    return rows, len(seen_ids)


def _read_tn3_rows(workdir: Path, genome: str) -> list[dict]:
    path = workdir / "tn3_out" / "genome.txt"
    rows: list[dict] = []
    if not path.is_file():
        return rows
    contig = ""
    cand = ""
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("QUERY:"):
            contig = line[len("QUERY:") :].strip().split()[0]
        elif line.startswith("*Candidate"):
            cand = line.strip("* ").strip()
            rows.append(
                {
                    "genome": genome,
                    "mge_type": "Tn3",
                    "contig": contig,
                    "start": "",
                    "end": "",
                    "strand": "",
                    "length_bp": "",
                    "name": cand,
                    "subtype": "Tn3+TA",
                    "source_tool": "Tn3+TA_finder",
                    "extra": "",
                }
            )
    return rows


def collect_genome_results(workdir: Path, genome: str) -> tuple[dict, list[dict]]:
    """Build unified mges.tsv rows and STATUS.json dict for one genome workdir."""
    timings = parse_timings(workdir / "timings.tsv")

    ice_rows = _read_ice_rows(workdir, genome)
    phage_rows = _read_phage_rows(workdir, genome)
    is_rows = _read_isfinder_rows(workdir, genome)
    integron_rows, integron_count = _read_integron_rows(workdir, genome)
    plasmid_rows = _read_plasmid_rows(workdir, genome)
    tn3_rows = _read_tn3_rows(workdir, genome)
    comptn_rows = _read_comptn_rows(workdir, genome)

    all_rows = (
        plasmid_rows
        + ice_rows
        + phage_rows
        + is_rows
        + integron_rows
        + tn3_rows
        + comptn_rows
    )

    mges_path = workdir / "mges.tsv"
    tmp = mges_path.with_name(f".mges.tsv.tmp.{os.getpid()}")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=MGE_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(all_rows)
    os.replace(tmp, mges_path)

    def val(step_name: str, count: int):
        if step_name not in timings:
            return "FAILED"
        return count if timings[step_name][1] == 0 else "FAILED"

    status = {
        "done": True,
        "ICE": val("ice", len(ice_rows)),
        "phage": val("phispy", len(phage_rows)),
        "IS": val("isfinder", len(is_rows)),
        "integron": val("integron", integron_count),
        "plasmid": val("pulse", len(plasmid_rows)),
        "Tn3": val("tn3", len(tn3_rows)),
        "comp_Tn": val("comptn", len(comptn_rows)),
    }
    write_status(workdir / "STATUS.json", status)
    return status, all_rows


def aggregate_batch_outputs(outdir: Path) -> None:
    """Write summary.tsv, timings_all.tsv and mges_all.tsv atomically."""
    summary_lines = ["\t".join(SUMMARY_COLUMNS)]
    timings_lines: list[str] = []
    mges_header = "\t".join(MGE_COLUMNS)
    mges_lines: list[str] = [mges_header]

    for status_path in sorted(outdir.glob("*/STATUS.json")):
        genome_dir = status_path.parent
        genome = genome_dir.name
        try:
            d = json.loads(status_path.read_text(encoding="utf-8"))
        except Exception:
            continue
        summary_lines.append(
            "\t".join(str(d.get(col, "")) for col in SUMMARY_COLUMNS[1:])
            if False
            else "\t".join(
                [genome] + [str(d.get(col, "")) for col in SUMMARY_COLUMNS[1:]]
            )
        )
        tpath = genome_dir / "timings.tsv"
        if tpath.is_file():
            for line in tpath.read_text(encoding="utf-8").splitlines():
                if line.strip():
                    timings_lines.append(f"{genome}\t{line}")
        mpath = genome_dir / "mges.tsv"
        if mpath.is_file():
            lines = mpath.read_text(encoding="utf-8").splitlines()
            if len(lines) > 1:
                mges_lines.extend(lines[1:])

    _atomic_write_text(outdir / "summary.tsv", "\n".join(summary_lines) + "\n")
    _atomic_write_text(
        outdir / "timings_all.tsv",
        ("\n".join(timings_lines) + "\n") if timings_lines else "",
    )
    _atomic_write_text(outdir / "mges_all.tsv", "\n".join(mges_lines) + "\n")


def clean_genome_name(path: str | Path) -> str:
    name = Path(path).name
    return re.sub(r"\.(fna|fa|fasta)(\.gz)?$", "", name)
