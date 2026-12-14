# flashMGEpipeline — bacterial mobile genetic element detection pipeline

Single-genome pipeline for detecting mobile genetic elements in draft bacterial genomes:

1. **annotation** — prodigal (CDS) + aragorn (tRNA) → pVOG consensus DIAMOND annotation
   (phage-related proteins) → GenBank via `fna2gbk.py`
2. **pulse** — plasmids (PLSDB mash sketch + megablast)
3. **ICEfinder-opt** — ICE / IME / AICE predictions
4. **PhiSpy** — prophages via a locally saved 500-tree RandomForest model
5. **abricate + ISfinder** — insertion sequences, megablast, minid 80 / mincov 80
6. **IntegronFinder** — integrons, reusing the pipeline's prodigal proteins

## Layout

```
flashMGEpipeline/                   git repo (this directory)
├── envs/
│   ├── environment.yml             micromamba env `mge` export (no builds)
│   ├── environment-amr.yml         micromamba env `amr` export (abricate)
│   ├── environment.lock.txt        micromamba explicit URL lock (mge)
│   ├── environment-amr.lock.txt    micromamba explicit URL lock (amr)
│   └── post_install.sh             applies patches/*.patch to the envs (idempotent)
├── patches/                        source patches against the conda packages
│   ├── isescan_phmmer_diamond.patch          (legacy ISEScan patch, not used by default)
│   ├── integron_protdb_customdb.patch        CustomDB per-replicon protein filter
│   ├── integron_infernal_localmax_nomax.patch local_max cmsearch without --max
│   ├── integron_init_commit.patch            no `git` call at import
│   ├── phispy_kmeans_seed.patch              KMeans random_state=42
│   └── abricate_megablast.patch              blastn -task blastn -> megablast
├── scripts/
│   ├── config.sh                   paths (envs, mge_data, model, pvog db, pulse)
│   ├── mge_pipeline.sh             per-genome pipeline (STATUS.json + timings.tsv)
│   ├── mge_batch.sh                rush batch runner → summary.tsv + timings_all.tsv
│   ├── fna2gbk.py                  FASTA + prodigal GFF + aragorn tRNA -> GenBank
│   ├── pvog_annot.py               DIAMOND pVOG hits -> prodigal gene products
│   ├── phispy_cached.py            PhiSpy wrapper using the saved RF model
│   └── integron_annot_parser.py    prodigal header parser for --annot-parser
├── icefinder-opt/                  vendored fork (upstream + local changes)
├── models/                         model metadata (json); the .joblib lives in mge_data
├── db/MANIFEST.tsv                 DB / model assets: sizes, sha256, sources
└── tests/
    ├── golden/summary.tsv          golden summary for a small test set
    └── check_golden.sh             compare a new summary.tsv against the golden
```

Data (not in git) lives in a sibling directory of the repo:

```
mge_data/
├── models/phispy_rf500_seed42.joblib
├── pvog/pvog_consensus.{faa,dmnd}
└── pulse_db/plsdb/
```

The `isfinder` database for abricate lives inside the `amr` env
(`micromamba/envs/amr/db/isfinder/`).

## Usage

```bash
# paths are derived from the repo location; override with
# MGE_BASE / MGE_MAMBA / MGE_DATA / PULSE_BIN / PULSE_DB if needed

# one genome
scripts/mge_pipeline.sh <genome.fna.gz> <workdir>

# batch
find genomes/ -name '*.fna.gz' > list.txt
scripts/mge_batch.sh list.txt out/batch 32

# regression check
tests/check_golden.sh out/batch/summary.tsv
```

Outputs per genome in `<workdir>`: `STATUS.json` (ICE/phage/IS/integron/plasmid counts),
`timings.tsv`, per-tool logs and result files (`pulse.tsv`, `isfinder.tsv`, `ice_out/`,
`phispy_out/`, `inf_out/`), `genome.gbk`, `anno.*`.

## Environment / patches

Two micromamba envs (`mge` and `amr`), package lists pinned in
`envs/environment*.yml` / `envs/environment*.lock.txt`:

| env | packages |
|---|---|
| mge | prodigal, aragorn, hmmer, blast, diamond, vmatch, macsyfinder, phispy, integron_finder, biopython, scikit-learn, pandas, … |
| amr | abricate (+ perl) |

`patches/` records every edit made to files installed by the packages. Re-apply with
`bash envs/post_install.sh` (idempotent).

The pipeline sets `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NUMEXPR_NUM_THREADS=1` to avoid BLAS thread pools spinning up inside short-lived
subprocesses.

## DB / model provenance

See `db/MANIFEST.tsv` (sha256, source, notes):
- **pvog_consensus** — pVOG HMM database → `hmmemit -c` → `diamond makedb`
- **phispy_rf** — trained from PhiSpy's `trainSet_genericAll.txt` (seed 42); metadata
  in `models/phispy_rf500_seed42.json`
- **isfinder_abricate** — ISfinder sequences filtered to `mge_type == IS`
- **pulse_db** — PLSDB BLAST db + mash sketches (`sequences.msh` is a `-s 100` sketch)

## Golden test

`tests/golden/summary.tsv` holds expected per-genome counts for a small test set. After
any change, run the same genomes via `scripts/mge_batch.sh` and compare with
`tests/check_golden.sh`.
