# flashMGEpipeline — bacterial mobile genetic element detection pipeline

Single-genome pipeline for detecting mobile genetic elements in draft bacterial genomes:

1. **annotation** — prodigal (CDS) + aragorn (tRNA) → pVOG consensus DIAMOND annotation
   (phage-related proteins) → GenBank via `fna2gbk.py`
2. **pulse** — plasmids (PLSDB mash sketch + megablast)
3. **ICEfinder-opt** — ICE / IME / AICE predictions
4. **PhiSpy** — prophages via a locally saved 500-tree RandomForest model
5. **abricate + ISfinder** — insertion sequences, megablast, minid 80 / mincov 80
6. **IntegronFinder** — integrons, reusing the pipeline's prodigal proteins
7. **Tn3+TA_finder** — Tn3-family transposons with toxin-antitoxin modules, patched
   to a single combined-DB DIAMOND blastx (`--very-sensitive`) pass
8. **composite transposon heuristic** — `composite_transposon.py`: pairs same-family,
   same-strand ISfinder hits 2–30 kb apart (no external database or AMR input)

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
│   ├── integron_annot_parser.py    prodigal header parser for --annot-parser
│   ├── build_pvog_db.sh            build pVOG consensus DIAMOND db
│   ├── build_isfinder_db.sh        build abricate ISfinder db
│   └── composite_transposon.py     IS-pair composite transposon heuristic (ISfinder only)
├── icefinder-opt/                  vendored fork (upstream + local changes)
├── tnfinders/tn3-ta-finder/        Tn3+TA_finder.py (DIAMOND blastx) + db/*.faa
├── models/                         model metadata (json); the .joblib lives in mge_data
└── db/MANIFEST.tsv                 DB / model assets: sizes, sha256, sources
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
```

Outputs per genome in `<workdir>`: `STATUS.json` (ICE/phage/IS/integron/plasmid/Tn3/comp_Tn
counts, or `FAILED` for failed steps), `timings.tsv`, per-tool logs and result files
(`pulse.tsv`, `plasmid_typing.tsv`, `isfinder.tsv`, `comp_tn.tsv`, `ice_out/`, `phispy_out/`,
`inf_out/`, `tn3_out/`). Large intermediates such as `genome.fna`, `genome.gbk` and `anno.*` are removed
after each genome.

The batch output also contains `summary.tsv` (same counts keyed by genome) and
`timings_all.tsv`. Re-running a batch skips only clean, completed genomes; failed or
incomplete genomes are retried. Genome basenames after removing `.fna.gz` must be unique.
`BATCH_DONE` is written only after both `rush` and summary aggregation succeed.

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

## Databases and models — where they live

Databases are **not** committed to this repository (binary blobs: PLSDB is ~10 GB, the
PhiSpy model 444 MB, the pVOG HMM download ~768 MB). They are expected in a data
directory (`$MGE_DATA`, default `../mge_data` next to the repo) and in the `amr` env:

| asset | expected path | where to get it / how to build it |
|---|---|---|
| PLSDB + sketches (pulse) | `$MGE_DATA/pulse_db/plsdb/` | PLSDB release via `pulse --getdb` (or manually: `sequences.fasta.bz2` → `sequences.fasta`; `makeblastdb -in sequences.fasta -dbtype nucl -parse_seqids -out sequences`; `mash sketch -i -k 21 -s 100 sequences.fasta -o sequences.msh`; `nuccore.csv`, `taxonomy.csv`, `biosample.csv`) |
| pVOG consensus DIAMOND db | `$MGE_DATA/pvog/pvog_consensus.{faa,dmnd}` | `scripts/build_pvog_db.sh` (downloads Phigaro's `allpvoghmms`, `hmmemit -c`, `diamond makedb`) |
| PhiSpy RF model | `$MGE_DATA/models/phispy_rf500_seed42.joblib` | trained automatically by `scripts/phispy_cached.py` on first run (500 trees, seed 42) from PhiSpy's bundled `trainSet_genericAll.txt`; metadata in `models/phispy_rf500_seed42.json` |
| ISfinder database (abricate) | `$M/envs/amr/db/isfinder/sequences` | `scripts/build_isfinder_db.sh` (github.com/famiji/ISfinder-database, `mge_type == IS` entries) |
| pulse binary | `$PULSE_BIN` (default `$BASE/pulse/pulse`) | build from the pulse repository |
| PhiSpy training set | inside the `mge` env (`PhiSpyModules/data/`) | shipped with PhiSpy |

`db/MANIFEST.tsv` lists the sizes, sha256 and sources of the files used to build this
pipeline. Override any location with `MGE_DATA`, `MGE_MAMBA`, `MGE_BASE`, `PULSE_BIN`,
`PULSE_DB` or `PHISPY_RF_MODEL`.

## PLSDB plasmid classification

`mge_pipeline.sh` adds a `plasmid_typing` step right after Pulse:

- `plasmid_typing.tsv`: same rows/columns as `pulse.tsv`, plus PLSDB metadata classification columns:
  `plsdb_acc`, `plsdb_rep_type`, `plsdb_rep_type_accession`, `plsdb_relaxase_type`,
  `plsdb_mpf_type`, `plsdb_orit_type`, `plsdb_mobility`, `plsdb_pmlst_scheme`,
  `plsdb_pmlst_st`, `plsdb_pmlst_alleles`, `plsdb_cluster_primary`,
  `plsdb_cluster_secondary`, `plsdb_host_range_rank`, `plsdb_host_range_name`,
  `plsdb_plasmidfinder`, `plsdb_type`, `plsdb_type_source`
- `plsdb_type` is the PLSDB MOB-cluster `primary_cluster_id`; there is no fallback to
  `rep_type` or `PlasmidFinder` metadata. `plsdb_plasmidfinder` is retained as annotation.
  If no `primary_cluster_id` is available, `plsdb_type` is empty and `plsdb_type_source`
  is `missing_mob_cluster`.
- Metadata source: PLSDB 2025 `download_meta.tar.gz`, unpacked to
  `$MGE_DATA/plsdb2025_meta` by default (override with `PLSDB_META_DIR`).
- Build/refresh the compact SQLite lookup once with:
  `python3 scripts/build_plsdb_typing_db.py --meta-dir "$MGE_DATA/plsdb2025_meta"`
  (creates `plsdb_typing.sqlite`; override path with `PLSDB_TYPING_DB`).
- If the SQLite file is missing the `plasmid_typing` step fails and the rest of
  the pipeline still runs; run the builder to enable classification.


## Integron class annotation

The `integron` step runs IntegronFinder with `--promoter-attI`, and the patched
IntegronFinder outputs an additional `integron_class` column in `*.integrons`:
`class1`, `class2`, `class3` (or e.g. `class1+class3` when multiple class
motifs are found), or `unknown` when no class-specific attI/promoter motif is
detected. This is based on IntegronFinder's class-specific attI/promoter motifs
(classes 1, 2 and 3 where known); `complete/CALIN/In0` remains the structural
`type` column. See `patches/integron_class.patch`.
