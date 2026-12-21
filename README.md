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

- Linux x86_64 (bundled micromamba environments target Linux)
- [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html)
- Python 3.10+ (for the `mgeseeker` CLI package)
- ≥25 GB free disk space where `$MGE_BASE` lives, plus ~4 GB temporary space in `/tmp`
- ≥4 GB RAM recommended (on a 2 GB host, add temporary swap and use `-j 1`)
- Input genome assemblies in `.fna.gz` or `.fna` format

---

## Installation

On a minimal CentOS/RHEL 8 host, install basic system tools first:

```bash
sudo yum install -y git make gcc curl gzip tar
```

Choose a base directory with ≥25 GB free space:

```bash
export MGE_BASE=${MGE_BASE:-$HOME/mge}
export MGE_DATA="$MGE_BASE/mge_data"
mkdir -p "$MGE_BASE" "$MGE_DATA"/{models,pvog,plsdb2025_meta,pulse_db}
```

### 1. Clone MGEseeker and install the CLI

```bash
cd "$MGE_BASE"
git clone https://github.com/famiji/MGEseeker.git
pip install -e "$MGE_BASE/MGEseeker"
mgeseeker --version
```

### 2. Install the single micromamba environment and apply patches

MGEseeker now needs only **one** micromamba environment (`mge`). Both `pulse` and `fuse` are distributed as standalone binaries, and `mgeseeker batch` uses Python concurrency natively.

```bash
mkdir -p "$MGE_BASE/micromamba"
cd "$MGE_BASE/micromamba"
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj bin/micromamba

export MAMBA_ROOT_PREFIX="$MGE_BASE/micromamba"
./bin/micromamba create -y -p "$MAMBA_ROOT_PREFIX/envs/mge" \
  -f "$MGE_BASE/MGEseeker/envs/environment.yml"

./bin/micromamba clean --all -y
mgeseeker patch
```

### 3. Install Pulse and Fuse binaries

Download the prebuilt Linux x86_64 binaries from [Pulse Releases](https://github.com/famiji/pulse/releases) and [Fuse Releases](https://github.com/famiji/fuse/releases):

```bash
mkdir -p "$MGE_BASE/pulse" "$MGE_BASE/fuse"
curl -L -o "$MGE_BASE/pulse/pulse" \
  https://github.com/famiji/pulse/releases/latest/download/pulse-linux-amd64
chmod +x "$MGE_BASE/pulse/pulse"

curl -L -o /tmp/fuse.tar.gz \
  https://github.com/famiji/fuse/releases/latest/download/fuse_Linux_x86_64.tar.gz
tar xzf /tmp/fuse.tar.gz -C "$MGE_BASE/fuse" fuse
rm -f /tmp/fuse.tar.gz
chmod +x "$MGE_BASE/fuse/fuse"
```

Or build either tool from source ([famiji/pulse](https://github.com/famiji/pulse), [famiji/fuse](https://github.com/famiji/fuse)).

### 4. Download and build databases

```bash
# PLSDB (Pulse) + pVOG (PhiSpy) + ISfinder (Fuse)
mgeseeker db --china --segs 5
```

Omit `--china` to fetch PLSDB from Figshare instead of the ScienceDB mirror.

Then download the two PLSDB 2025 metadata tables used for plasmid typing:

```bash
curl -L -o /tmp/plsdb2025_meta.tar.gz \
  https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download_meta.tar.gz
tar xzf /tmp/plsdb2025_meta.tar.gz -C "$MGE_DATA/plsdb2025_meta" \
  typing.csv plasmidfinder.csv
rm -f /tmp/plsdb2025_meta.tar.gz

python3 "$MGE_BASE/MGEseeker/scripts/build_plsdb_typing_db.py" \
  --meta-dir "$MGE_DATA/plsdb2025_meta"
```

The PhiSpy RandomForest model (`phispy_rf500_seed42.joblib`, ~444 MB) is trained automatically on the first run and cached under `$MGE_DATA/models/`.

### 5. Verify installation

```bash
mgeseeker check
```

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
