# MGEseeker

**MGEseeker** is a unified command-line pipeline for detecting mobile genetic elements (MGEs) in bacterial genome assemblies.

| Element | Tool / Database | Primary Output |
|---|---|---|
| Plasmid | [Pulse](https://github.com/famiji/pulse) + PLSDB | `pulse.tsv`, `plasmid_typing.tsv` |
| ICE / IME / AICE | vendored `icefinder-opt` | `ice_out/ICE_details.tsv` |
| Prophage | PhiSpy (cached RandomForest model) | `phispy_out/prophage_coordinates.tsv` |
| Insertion sequence | [Fuse](https://github.com/famiji/fuse) + ISfinder | `isfinder.tsv` |
| Integron | IntegronFinder (patched, with class) | `inf_out/*/*.integrons` |
| Tn3 family | Tn3+TA_finder | `tn3_out/genome.txt` |
| Composite transposon | ISfinder-pair heuristic | `comp_tn.tsv` |

Every genome run also writes a unified table (`mges.tsv`), a compact status summary (`STATUS.json`), and per-step timings/exit codes (`timings.tsv`). Failed steps do not abort the remaining steps.

---

## Requirements

- Linux x86_64
- ≥25 GB free disk space at your chosen install directory
- ≥4 GB RAM recommended (on a 2 GB host, use `-j 1`)
- Input genome assemblies in `.fna.gz` or `.fna` format

---

## Installation

Choose an install directory (for example `~/mge`) and run the installer:

```bash
git clone https://github.com/famiji/MGEseeker.git
cd MGEseeker
./install.sh ~/mge
```

The installer automatically fetches a portable runtime, creates the environment, applies patches, downloads `pulse` and `fuse`, installs the `mgeseeker` CLI, and downloads/builds all required databases (PLSDB, PLSDB typing metadata, pVOG, and ISfinder). The PhiSpy model is trained and cached automatically on the first run.

Add `mgeseeker` to your shell `PATH`:

```bash
export MGE_BASE=~/mge
export PATH="$MGE_BASE/micromamba/envs/mge/bin:$PATH"
```

Useful installer options:
- `./install.sh ~/mge --skip-db` — install tools and CLI only, skip database downloads.

---

## Quick Start

### Single genome

```bash
mgeseeker run -i /path/to/genome.fna.gz -o /path/to/workdir
```

Useful options:
- `--skip-phispy` — skip prophage prediction
- `--keep-intermediates` — keep `genome.fna`, `genome.gbk`, `anno.*`, and temp directories

### Batch (resumable)

```bash
find genomes/ -name '*.fna.gz' | sort > genomes.list
mgeseeker batch -l genomes.list -o results/batch -j 4
```

- Genome basenames (without `.fna.gz` / `.fa.gz` / `.fasta`) must be unique.
- On a 2 vCPU / 2 GB host, use `-j 1`.
- Re-running the same command skips genomes with a clean `STATUS.json` and retries failed/incomplete genomes.
- `BATCH_DONE` is written only when every genome succeeds.

Legacy shell wrappers (`scripts/mge_pipeline.sh` and `scripts/mge_batch.sh`) still work and delegate to `mgeseeker`.

---

## Output Format

Each genome work directory contains:

| File | Description |
|---|---|
| `mges.tsv` | Unified table of all detected MGEs across all 7 element types |
| `STATUS.json` | Element counts (`int` including `0`) or `"FAILED"` per step |
| `timings.tsv` | Per-step wall time (seconds) and exit code |
| `pulse.tsv` | Raw Pulse PLSDB hits |
| `plasmid_typing.tsv` | `pulse.tsv` plus PLSDB metadata typing columns |
| `ice_out/ICE_details.tsv` | ICE / IME / AICE predictions |
| `phispy_out/prophage_coordinates.tsv` | Prophage coordinates |
| `isfinder.tsv` | Fuse ISfinder hits (`minid 80`, `mincov 80`) |
| `inf_out/*/*.integrons` | IntegronFinder output with `integron_class` column |
| `tn3_out/genome.txt` | Tn3+TA_finder report |
| `comp_tn.tsv` | Composite transposon candidates (2–30 kb same-family/strand IS pairs) |

Batch output directory additionally contains:
- `summary.tsv` — counts per genome
- `mges_all.tsv` — merged unified MGE table across all genomes
- `timings_all.tsv` — per-step timings across all genomes
- `BATCH_DONE` — marker written when all genomes finish cleanly

### Unified `mges.tsv` columns

```text
genome  mge_type  contig  start  end  strand  length_bp  name  subtype  source_tool  extra
```

### Example `STATUS.json`

```json
{"done": true, "ICE": 1, "phage": 6, "IS": 19, "integron": 1, "plasmid": 3, "Tn3": 1, "comp_Tn": 0}
```

Note: `integron` counts unique `ID_integron` values rather than individual component rows.

---

## Repository Structure

```text
MGEseeker/
├── pyproject.toml               # package metadata, `mgeseeker` console script, ruff/pytest config
├── LICENSE                      # MIT license + third-party license notices
├── .github/workflows/ci.yml     # GitHub Actions CI (ruff + pytest + CLI smoke check)
├── mgeseeker/                   # core Python package
│   ├── cli.py                   # unified CLI (run, batch, check, patch, db)
│   ├── config.py                # MGEConfig dataclass & env resolution
│   ├── runner.py                # single-genome pipeline orchestration
│   ├── batch.py                 # concurrent, resumable batch runner
│   ├── results.py               # unified mges.tsv, STATUS.json, summary.tsv aggregation
│   ├── setup_tools.py           # check / patch / db helpers
│   └── composite_tn.py          # IS-pair composite transposon heuristic
├── tests/                       # integration tests (no mocks)
├── envs/                        # micromamba YAML/lock files + post_install.sh
├── patches/                     # portable patches for installed conda packages
├── scripts/                     # database builders & backward-compatible wrappers
├── icefinder-opt/               # vendored ICEfinder-opt (CC BY-NC-SA 4.0)
├── tnfinders/tn3-ta-finder/     # vendored Tn3+TA_finder (AGPL-3.0)
├── models/                      # PhiSpy RF model metadata JSON
└── db/MANIFEST.tsv              # reference database/model checksums
```

---

## Configuration

Override defaults via environment variables:

| Variable | Default |
|---|---|
| `MGE_ROOT` | repository root |
| `MGE_BASE` | parent of `MGE_ROOT` |
| `MGE_MAMBA` | `$MGE_BASE/micromamba` |
| `MGE_DATA` | `$MGE_BASE/mge_data` |
| `PULSE_BIN` | `$MGE_BASE/pulse/pulse` |
| `PULSE_DB` | `$MGE_DATA/pulse_db` |
| `FUSE_BIN` | `$MGE_BASE/fuse/fuse` |
| `FUSE_DB` | `$MGE_DATA/fuse_db` |
| `PLSDB_META_DIR` | `$MGE_DATA/plsdb2025_meta` |
| `PLSDB_TYPING_DB` | `$PLSDB_META_DIR/plsdb_typing.sqlite` |
| `PHISPY_RF_MODEL` | `$MGE_DATA/models/phispy_rf500_seed42.joblib` |
| `PVOG_DB` | `$MGE_DATA/pvog/pvog_consensus.dmnd` |
| `TN3_TA_FINDER` | `$MGE_ROOT/tnfinders/tn3-ta-finder/Tn3+TA_finder.py` |

---

## Development

```bash
pip install -e . pytest ruff
ruff check mgeseeker tests
pytest
mgeseeker --help
```

---

## Third-Party Licenses

- `icefinder-opt`: CC BY-NC-SA 4.0 (see `icefinder-opt/LICENSE`)
- `tn3-ta-finder`: AGPL-3.0 (see `tnfinders/tn3-ta-finder/LICENSE`)
- Pulse (`famiji/pulse`, GPL-3.0) and Fuse (`famiji/fuse`)
- PhiSpy, IntegronFinder, BLAST+, DIAMOND, Prodigal, ARAGORN, HMMER, Mash, PLSDB, ISfinder, pVOG: retain their upstream licenses.
