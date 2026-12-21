# MGEseeker

MGEseeker is a single-genome pipeline for identifying mobile genetic elements (MGEs) in
bacterial genome assemblies. It combines plasmid typing, ICE/IME prediction, prophage
prediction, insertion sequences, integrons, Tn3-family transposons and a composite
transposon heuristic into one reproducible command-line workflow.

| Element | Tool / database | Main output |
|---|---|---|
| Plasmid | [Pulse](https://github.com/famiji/pulse) + PLSDB | `pulse.tsv`, `plasmid_typing.tsv` |
| ICE / IME / AICE | vendored `icefinder-opt` | `ice_out/ICE_details.tsv` |
| Prophage | PhiSpy (cached RandomForest model) | `phispy_out/prophage_coordinates.tsv` |
| Insertion sequence | abricate + ISfinder | `isfinder.tsv` |
| Integron | IntegronFinder (patched) | `inf_out/*/*.integrons` |
| Tn3 family | Tn3+TA_finder | `tn3_out/genome.txt` |
| Composite transposon | ISfinder-pair heuristic | `comp_tn.tsv` |

The pipeline runs each step independently, records exit codes and wall times, and writes a
compact `STATUS.json` summary per genome. Failed steps do not stop the remaining steps.

---

## Requirements

- Linux x86_64 (the bundled environments target Linux; macOS is not supported by the locks)
- [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html)
- Git, curl, make, a C compiler, standard GNU utilities (`gzip`, `timeout`, `awk`)
- Go 1.26.3 if building [Pulse](https://github.com/famiji/pulse) from source
- **≥25 GB free disk space** on the filesystem where `$MGE_BASE` is installed (environments ~10 GB,
  PLSDB ~10–12 GB, PhiSpy model ~0.5 GB, working data), plus ~4 GB temporary space in `/tmp` for
  the PLSDB metadata archive
- **≥4 GB RAM recommended** (PhiSpy model training uses ~1 GB); on a 2 GB machine add temporary swap
- A genome assembly in **gzipped FASTA** format (`*.fna.gz`)

On a minimal CentOS/RHEL 8 host, install the basic tools first:

```bash
sudo yum install -y git make gcc curl gzip tar
```

Recommended directory layout (all paths are derived from the repo location, and every
location can be overridden by environment variables):

```text
$MGE_BASE/                      # default: parent directory of the MGEseeker repo
├── MGEseeker/                  # this repository
├── pulse/                      # Pulse source / binary
├── micromamba/                 # micromamba root prefix
│   └── envs/{mge,amr,tools}/
└── mge_data/                   # databases and models (not stored in git)
    ├── models/phispy_rf500_seed42.joblib
    ├── pvog/pvog_consensus.{faa,dmnd}
    ├── plsdb2025_meta/         # PLSDB metadata + plsdb_typing.sqlite
    └── pulse_db/plsdb/         # PLSDB sequences + Mash/BLAST databases
```

---

## Installation

The commands below use Bash and a base directory on a filesystem with at least 25 GB free.
The default is `~/mge`; if your home directory is small (for example on an Alibaba Cloud ECS data
disk), choose another path such as `/data2/mge` and keep using `MGE_BASE` throughout:

```bash
export MGE_BASE=${MGE_BASE:-$HOME/mge}
mkdir -p "$MGE_BASE"
```

### 1. Clone the repositories

```bash
cd "$MGE_BASE"
git clone https://github.com/famiji/MGEseeker.git
git clone https://github.com/famiji/pulse.git
```

> The Pulse source repository must be accessible to the installing user. If it is private or
> unavailable, obtain a Pulse binary separately and set `PULSE_BIN=/path/to/pulse` instead of
> building from source.

### 2. Install micromamba and the three environments

```bash
mkdir -p "$MGE_BASE/micromamba"
cd "$MGE_BASE/micromamba"
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj bin/micromamba

export MAMBA_ROOT_PREFIX="$MGE_BASE/micromamba"
./bin/micromamba create -y -p "$MAMBA_ROOT_PREFIX/envs/mge" \
  -f "$MGE_BASE/MGEseeker/envs/environment.yml"
./bin/micromamba create -y -p "$MAMBA_ROOT_PREFIX/envs/amr" \
  -f "$MGE_BASE/MGEseeker/envs/environment-amr.yml"
./bin/micromamba create -y -p "$MAMBA_ROOT_PREFIX/envs/tools" \
  -c conda-forge -c bioconda rush=0.11.1
```

Clean the package cache after creating the environments to recover several GB of disk space:

```bash
"$MGE_BASE/micromamba/bin/micromamba" clean --all -y
```

The exact package URLs used to build the reference environments are recorded in
`envs/environment.lock.txt` and `envs/environment-amr.lock.txt`.

Apply the local patches to the environments (idempotent):

```bash
export MGE_BASE MGE_MAMBA="$MGE_BASE/micromamba"
bash "$MGE_BASE/MGEseeker/envs/post_install.sh"
```

`post_install.sh` uses `$MGE_MAMBA` if set, otherwise `$MGE_BASE/micromamba`. If your
repository is not under `$MGE_BASE/MGEseeker`, export `MGE_BASE` or `MGE_MAMBA` first.

### 3. Build Pulse

Pulse requires Go 1.26.3 (and BLAST+ and Mash, which are already installed in the `mge`
environment). Install Go under `$MGE_BASE/go`:

```bash
curl -Ls https://go.dev/dl/go1.26.3.linux-amd64.tar.gz -o /tmp/go.tgz
tar -C "$MGE_BASE" -xzf /tmp/go.tgz
rm -f /tmp/go.tgz
export PATH="$MGE_BASE/go/bin:$PATH"
go version
```

Then build Pulse:

```bash
cd "$MGE_BASE/pulse"
make pulse
cp bin/pulse pulse
```

`scripts/config.sh` looks for `$MGE_BASE/pulse/pulse` by default. If you keep the
binary elsewhere, export `PULSE_BIN=/absolute/path/to/pulse`.

### 4. Download and build databases

All database files live under `$MGE_DATA` (default `$MGE_BASE/mge_data`). Create the
directories first:

```bash
export MGE_DATA="$MGE_BASE/mge_data"
mkdir -p "$MGE_DATA"/{models,pvog,plsdb2025_meta,pulse_db}
```

#### 4.1 PLSDB sequences for Pulse

```bash
"$MGE_BASE/pulse/pulse" --getdb --china --segs 5 -datadir "$MGE_DATA/pulse_db"
```

This downloads PLSDB and prepares `sequences.fasta`, BLAST indexes, Mash sketch and
metadata under `$MGE_DATA/pulse_db/plsdb/`. Use `--getdb` without `--china` to fetch from
Figshare instead. Run `$MGE_BASE/pulse/pulse -check` to verify BLAST/Mash dependencies.

#### 4.2 PLSDB metadata for plasmid classification

Download the PLSDB 2025 metadata archive and extract only the two tables needed by the
pipeline (`typing.csv` and `plasmidfinder.csv`) to save ~5 GB of disk:

```bash
curl -L -o /tmp/plsdb2025_meta.tar.gz \
  https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download_meta.tar.gz
tar xzf /tmp/plsdb2025_meta.tar.gz -C "$MGE_DATA/plsdb2025_meta" \
  typing.csv plasmidfinder.csv
rm -f /tmp/plsdb2025_meta.tar.gz
```

The archive stores both files at its top level. If you downloaded a different PLSDB
metadata archive, make sure `typing.csv` and `plasmidfinder.csv` are directly inside
`$MGE_DATA/plsdb2025_meta`.

Build the compact SQLite lookup used by the per-genome step:

```bash
python3 "$MGE_BASE/MGEseeker/scripts/build_plsdb_typing_db.py" \
  --meta-dir "$MGE_DATA/plsdb2025_meta"
```

This creates `$MGE_DATA/plsdb2025_meta/plsdb_typing.sqlite`. Override the metadata
directory or database path with `PLSDB_META_DIR` / `PLSDB_TYPING_DB`.

#### 4.3 pVOG consensus DIAMOND database

```bash
bash "$MGE_BASE/MGEseeker/scripts/build_pvog_db.sh"
```

This downloads Phigaro's `allpvoghmms`, emits consensus sequences and builds
`$MGE_DATA/pvog/pvog_consensus.dmnd`.

#### 4.4 ISfinder database for abricate

```bash
bash "$MGE_BASE/MGEseeker/scripts/build_isfinder_db.sh"
```

This downloads [famiji/ISfinder-database](https://github.com/famiji/ISfinder-database),
keeps `mge_type == IS` entries and installs the `isfinder` database inside the `amr`
environment.

#### 4.5 PhiSpy RandomForest model

No separate download is required. On the first run, `scripts/phispy_cached.py` trains a
500-tree model (`random_state=42`) from PhiSpy's bundled
`trainSet_genericAll.txt` and saves it to
`$MGE_DATA/models/phispy_rf500_seed42.joblib` (about 444 MB). The first genome is slower
because of training; later runs reuse the cached model. Set `PHISPY_RF_MODEL` to use a
model at another path. Model metadata (features, checksum, training rows) is in
`models/phispy_rf500_seed42.json`.

On a memory-constrained machine (2 GB RAM, no swap), add temporary swap before the first
run to avoid the OOM killer, for example:

```bash
sudo fallocate -l 2G /swapfile_mge && sudo chmod 600 /swapfile_mge
sudo mkswap /swapfile_mge && sudo swapon /swapfile_mge
```

### 5. Check the installation

```bash
source "$MGE_BASE/MGEseeker/scripts/config.sh"
command -v prodigal aragorn diamond hmmemit abricate integron_finder rush makeblastdb mash
"$PULSE_BIN" -check
```

If any command is missing, verify `MGE_BASE`, `MGE_MAMBA` and that the `tools` env
contains `rush`.

---

## Usage

### Run one genome

The input must be a gzipped FASTA file. The work directory is recreated on every run:

```bash
cd "$MGE_BASE/MGEseeker"
scripts/mge_pipeline.sh /path/to/genome.fna.gz /path/to/workdir
```

For an uncompressed assembly:

```bash
gzip -c assembly.fna > assembly.fna.gz
scripts/mge_pipeline.sh assembly.fna.gz workdir
```

Inspect the result:

```bash
cat workdir/STATUS.json
column -t -s $'\t' workdir/timings.tsv
```

### Run a batch

Create a list with one absolute or relative `.fna.gz` path per line:

```bash
find genomes/ -name '*.fna.gz' | sort > genomes.list
scripts/mge_batch.sh genomes.list results/batch 16
```

- The third argument is the number of concurrent genomes (default `2`).
- **Choose the concurrency for your machine**: each genome can use ~1–2 GB RAM and runs PhiSpy
  with 2 threads plus BLAST. On a 2-vCPU / 2 GB host use `jobs=1`; running two genomes concurrently
  on such a host caused heavy swap/thrashing, timeout of the PhiSpy step (exit 124), and an
  unresponsive SSH session during testing.
- Genome basenames (without `.fna.gz`) must be unique and are used as output directory names.
- Re-running the same batch skips genomes with a clean `STATUS.json` and retries failed
  or incomplete genomes.
- `BATCH_DONE` is written only when every genome and the summary aggregation finish.
- `results/batch/summary.tsv` contains the count columns for all genomes;
  `results/batch/timings_all.tsv` contains per-step timings for all genomes.

---

## Input

- Gzipped nucleotide FASTA (`.fna.gz`), typically a draft bacterial genome assembly.
- Multi-contig assemblies are supported (`prodigal -p single`).
- No pre-existing annotation is required.

---

## Output

Each genome work directory contains:

| File | Description |
|---|---|
| `STATUS.json` | Counts for `ICE`, `phage`, `IS`, `integron`, `plasmid`, `Tn3`, `comp_Tn` |
| `timings.tsv` | Per-step name, wall time (seconds) and exit code |
| `pulse.tsv` | Pulse plasmid table (PLSDB hits) |
| `plasmid_typing.tsv` | `pulse.tsv` plus PLSDB classification columns |
| `ice_out/ICE_details.tsv` | ICE / IME / AICE predictions |
| `phispy_out/prophage_coordinates.tsv` | Prophage coordinates |
| `isfinder.tsv` | abricate ISfinder hits (`minid 80`, `mincov 80`) |
| `inf_out/*/*.integrons` | IntegronFinder results with `integron_class` column |
| `tn3_out/genome.txt` | Tn3+TA_finder report |
| `comp_tn.tsv` | Composite transposon candidates |
| `<step>.log`, `*.err` | Per-step stdout/stderr logs |

`STATUS.json` values:

- integer (`0` included): step exited 0 and reported that many elements (`integron` counts unique
  `ID_integron` values, not individual component rows);
- `"FAILED"`: the step exited non-zero (including a step that produced no output).

Use the exit code column of `timings.tsv` and the corresponding `<step>.log` to diagnose a
failure. Large intermediates (`genome.fna`,
`genome.gbk`, `anno.*` and temporary BLAST directories) are deleted after each genome.

### `plasmid_typing.tsv` columns

All columns of `pulse.tsv` are kept, plus:

`plsdb_acc`, `plsdb_rep_type`, `plsdb_rep_type_accession`, `plsdb_relaxase_type`,
`plsdb_mpf_type`, `plsdb_orit_type`, `plsdb_mobility`, `plsdb_pmlst_scheme`,
`plsdb_pmlst_st`, `plsdb_pmlst_alleles`, `plsdb_cluster_primary`,
`plsdb_cluster_secondary`, `plsdb_host_range_rank`, `plsdb_host_range_name`,
`plsdb_plasmidfinder`, `plsdb_type`, `plsdb_type_source`.

`plsdb_type` is the PLSDB MOB-cluster `primary_cluster_id`; there is no fallback to
rep-type or PlasmidFinder metadata. If no `primary_cluster_id` exists, `plsdb_type` is
empty and `plsdb_type_source` is `missing_mob_cluster`. If the SQLite lookup is missing,
the `plasmid_typing` step fails but the rest of the pipeline continues.

### Integron class annotation

The `integron` step runs IntegronFinder with `--promoter-attI`. The patched IntegronFinder
adds an `integron_class` column to `*.integrons`: `class1`, `class2`, `class3`,
combinations such as `class1+class3`, or `unknown` when no class-specific attI/promoter
motif is detected. The structural `complete/CALIN/In0` type remains in the `type` column.
See `patches/integron_class.patch`.

### Composite transposon heuristic

`scripts/composite_transposon.py` pairs ISfinder hits that:

- belong to the same IS family;
- are in the same orientation;
- are separated by 2–30 kb.

It needs only `isfinder.tsv` and does not require AMR annotations. Output columns are
documented at the top of the script.

---

## Pipeline steps

1. `prodigal` predicts CDS; `aragorn` predicts tRNAs.
2. `diamond` searches predicted proteins against the pVOG consensus database;
   `pvog_annot.py` assigns phage-related products; `fna2gbk.py` builds a GenBank file.
3. `pulse` searches the assembly against PLSDB; `annotate_pulse_plsdb.py` adds
   classification columns from the local SQLite lookup.
4. `icefinder-opt` predicts ICE / IME / AICE elements.
5. `phispy_cached.py` runs PhiSpy with the cached random-forest model.
6. `abricate` searches the ISfinder database.
7. `integron_finder` predicts integrons and annotates class using the patched parser.
8. `Tn3+TA_finder` detects Tn3-family transposons with toxin-antitoxin modules.
9. `composite_transposon.py` extracts IS-pair composite transposon candidates.

Each step has a timeout and logs its own output. The pipeline sets single-threaded BLAS
variables (`OMP_NUM_THREADS=1`, etc.) to avoid oversubscription in short-lived subprocesses.

---

## Configuration

All defaults are defined in `scripts/config.sh`; override with environment variables:

| Variable | Default | Purpose |
|---|---|---|
| `MGE_ROOT` | directory containing `scripts/` | repository root |
| `MGE_BASE` | parent of `MGE_ROOT` | base directory containing `micromamba`, `pulse`, `mge_data` |
| `MGE_MAMBA` | `$MGE_BASE/micromamba` | micromamba root prefix |
| `MGE_DATA` | `$MGE_BASE/mge_data` | database/model directory |
| `PULSE_BIN` | `$MGE_BASE/pulse/pulse` | Pulse executable |
| `PULSE_DB` | `$MGE_DATA/pulse_db` | Pulse/PLSDB database directory |
| `PLSDB_META_DIR` | `$MGE_DATA/plsdb2025_meta` | PLSDB metadata directory |
| `PLSDB_TYPING_DB` | `$PLSDB_META_DIR/plsdb_typing.sqlite` | compact PLSDB classification SQLite |
| `PHISPY_RF_MODEL` | `$MGE_DATA/models/phispy_rf500_seed42.joblib` | cached PhiSpy model |
| `TN3_TA_FINDER` | `.../tnfinders/tn3-ta-finder/Tn3+TA_finder.py` | Tn3+TA_finder script |

The pVOG database path is `$MGE_DATA/pvog/pvog_consensus.dmnd`.

---

## Repository layout

```text
MGEseeker/
├── envs/
│   ├── environment.yml             micromamba env `mge`
│   ├── environment-amr.yml         micromamba env `amr` (abricate)
│   ├── environment.lock.txt        package URL lock for mge
│   ├── environment-amr.lock.txt    package URL lock for amr
│   └── post_install.sh             apply patches to the envs (idempotent)
├── patches/                        patches against installed package sources
├── scripts/
│   ├── config.sh                   path configuration
│   ├── mge_pipeline.sh             single-genome pipeline
│   ├── mge_batch.sh                rush batch runner + summary aggregation
│   ├── fna2gbk.py                  FASTA + GFF + tRNA → GenBank
│   ├── pvog_annot.py               pVOG DIAMOND hits → gene products
│   ├── phispy_cached.py            PhiSpy wrapper with cached model
│   ├── integron_annot_parser.py    prodigal header parser for IntegronFinder
│   ├── annotate_pulse_plsdb.py     add PLSDB classification columns
│   ├── build_plsdb_typing_db.py    build PLSDB typing SQLite lookup
│   ├── build_pvog_db.sh            build pVOG DIAMOND database
│   ├── build_isfinder_db.sh        build abricate ISfinder database
│   └── composite_transposon.py     IS-pair composite transposon heuristic
├── icefinder-opt/                  vendored ICEfinder-opt
├── tnfinders/tn3-ta-finder/        Tn3+TA_finder + bundled databases
├── models/                         model metadata JSON
└── db/MANIFEST.tsv                 database/model sizes, SHA-256 and sources
```

`scripts/compute_M.py` and `scripts/compute_M_yearly_v4.py` are dataset-specific scoring
helpers for the authors' study and are not required for the core pipeline.

---

## Databases and versions

Database binaries are not committed to git. `db/MANIFEST.tsv` records the files, sizes,
SHA-256 checksums and sources used for the reference setup.

| Asset | Path | How to obtain |
|---|---|---|
| PLSDB + Pulse database | `$MGE_DATA/pulse_db/plsdb/` | `pulse --getdb --china -datadir "$MGE_DATA/pulse_db"` |
| PLSDB metadata | `$MGE_DATA/plsdb2025_meta/` | PLSDB 2025 `download_meta.tar.gz` |
| PLSDB typing SQLite | `$MGE_DATA/plsdb2025_meta/plsdb_typing.sqlite` | `scripts/build_plsdb_typing_db.py` |
| pVOG consensus DIAMOND | `$MGE_DATA/pvog/pvog_consensus.dmnd` | `scripts/build_pvog_db.sh` |
| PhiSpy RF model | `$MGE_DATA/models/phispy_rf500_seed42.joblib` | auto-trained on first run (seed 42) |
| ISfinder (abricate) | `$MAMBA/envs/amr/db/isfinder/` | `scripts/build_isfinder_db.sh` |

`PLSDB_META_DIR` points to the directory that contains `typing.csv` and
`plasmidfinder.csv`; the builder reads both and writes `plsdb_typing.sqlite`.

---

## Third-party tools and licenses

MGEseeker integrates and patches several open-source tools. Their original licenses and
attribution files are retained in their respective directories or environments:

- Pulse (`famiji/pulse`, GNU GPL-3.0) and PLSDB
- ICEfinder-opt (see `icefinder-opt/LICENSE` and `icefinder-opt/README.md`)
- PhiSpy (GPL-3.0), IntegronFinder, abricate, BLAST+, DIAMOND, Prodigal, ARAGORN,
  HMMER, Mash, Tn3+TA_finder (see `tnfinders/tn3-ta-finder/LICENSE`)
- ISfinder data via `famiji/ISfinder-database`
- pVOG / Phigaro HMM models

If you use MGEseeker in published work, cite the underlying tools and database versions
appropriate to the modules you used.

---

## Troubleshooting

### A step is `FAILED` or a run is incomplete

Inspect the per-step log and timing table:

```bash
column -t -s $'\t' workdir/timings.tsv
tail -50 workdir/pulse.err workdir/isfinder.err
```

The exit code in the third column of `timings.tsv` is the authoritative result for each
step; check the matching `<step>.log`.

### `plasmid_typing` fails

Verify `plsdb_typing.sqlite` exists and rebuild it:

```bash
export PLSDB_META_DIR="$MGE_BASE/mge_data/plsdb2025_meta"
python3 "$MGE_BASE/MGEseeker/scripts/build_plsdb_typing_db.py" --meta-dir "$PLSDB_META_DIR"
ls -lh "$PLSDB_META_DIR/plsdb_typing.sqlite"
```

### `rush: command not found`

The batch runner uses `rush` from the `tools` environment. Check:

```bash
source "$MGE_BASE/MGEseeker/scripts/config.sh"
command -v rush
```

If missing, install it into `$MGE_MAMBA/envs/tools`:

```bash
micromamba create -y -p "$MGE_MAMBA/envs/tools" -c conda-forge -c bioconda rush=0.11.1
```

### PhiSpy takes very long or cannot write the model

The first run trains the 444 MB model. Ensure `$MGE_DATA/models` exists and is writable,
or point `PHISPY_RF_MODEL` to a writable path. Subsequent runs load the cached model.

### Missing BLAST/Mash or Pulse database

Pulse uses tools from the `mge` environment (`blastn`, `makeblastdb`, `mash`). Source
`scripts/config.sh` before running or check:

```bash
source "$MGE_BASE/MGEseeker/scripts/config.sh"
"$PULSE_BIN" -check
ls "$PULSE_DB/plsdb/sequences.msh"
```

If the database is missing or incomplete, rerun `pulse --getdb --china --segs 5
-datadir "$PULSE_DB"`. The ScienceDB mirror (`--china`) can be slow or stall from some
networks/Hong Kong; retry later or omit `--china` to use Figshare where it is reachable.
If the download stalls partway, remove the incomplete `*.dl.*` files and retry, or build the
Pulse database manually from the PLSDB sequences FASTA:

```bash
cd "$PULSE_DB/plsdb"
bzip2 -dc sequences.fasta.bz2 > sequences.fasta
makeblastdb -in sequences.fasta -dbtype nucl -parse_seqids -out sequences
mash sketch -i -k 21 -s 100 sequences.fasta -o sequences
```

The pulse database also needs `nuccore.csv`, `taxonomy.csv` and `biosample.csv` beside those
files.

### Relative input/work paths

`mge_pipeline.sh` resolves relative `<genome.fna.gz>` and `<workdir>` against the current
directory before changing into the work directory. Use absolute paths in batch lists to
avoid ambiguity.

### Re-running a single genome

A single-genome run recreates `<workdir>`. Use `mge_batch.sh` for resumable batches.

---

## Issues and contributions

Please open an issue on GitHub with the command used, `timings.tsv`, `STATUS.json`, and the
relevant `<step>.log` file. Include `MGEseeker` version/commit and database release
versions where possible.
