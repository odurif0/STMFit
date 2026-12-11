# Data directory

All project data live here, inside the repository folder, and are **not
tracked** by git (`.gitignore`: `data/*` except this README and `.gitkeep`).
The folder is self-contained: no data path points outside the repository.

```
data/
  INDEX.tsv      one row per raw scan: where, what, what was decided (generated)
  raw/           one copy of every raw file, by sample then session; never edited
    NKN2/<session>/      6-mer (NKN)2: Cu(100) 2024 and 2025, Ag(111) 2025
    10_20mer/<session>/  10-20mer sessions, Cu(100) and Ag(111)
    K3N3/<session>/      KKKNNN 6-mer control, Cu(100), 27-29 Aug 2026 (user, 2026-12-11)
    notes/               SequenceAnalysis.xlsx, manual annotations, slides, profiles;
                         10_20mer_analysis/: the experimenters' acetylation readings
                         (deck, local table acetylation_readings.tsv, never tracked)
  sets/          working sets: relative symlinks into raw/ (generated)
    6mer_Cu100_benchmark/    benchmark scans (493: the 145-scan graded cohort,
                             240310_Cu100009, 347 added on 2026-10-19)
    10_20mer_curated/        the 19 usable 10-20mer scans selected by the
                             experimenters (2026-10-22): the working set
    10_20mer_targets/        11 former targets that no experimenter selected
    10_20mer_accepted/       Cu(100) 10-20mer candidates accepted by eye: the
                             user's review (2026-10-22) and the assistant's
                             blind sort of the undecided run scans (2026-12-11)
    10_20mer_candidates/     usable Cu(100) 10-20mer scans still awaiting the
                             visual review (2026-10-21)
    K3N3_Cu100/              K3N3 scans with one whole isolated chain, accepted
                             by eye before any method output (2026-12-11)
    6mer_Ag111/              (NKN)2 Ag(111) scans with one whole isolated chain,
                             accepted by eye (campaign AG, 2026-12-11)
```

**Rules.**

- `raw/` is never edited.
- Decisions live in tracked tables:
  - `benchmarks/chitosan_6mer_cu100_triage.tsv` holds one row per 6-mer Cu(100)
    scan. A non-empty `set` places the scan in that set; an empty `set` means
    discarded, and `motif` says why. Discarded scans get no folder.
  - `benchmarks/chitosan_10_20mer_curated.tsv` lists the scans the
    experimenters selected: `10_20mer_curated` (usable) or set aside with a
    motif (several molecules, cut chain, broken molecule).
  - `benchmarks/chitosan_10_20mer_targets.tsv` lists the 11 remaining former
    targets.
  - `benchmarks/chitosan_10_20mer_cu100_triage.tsv` holds one row per other
    Cu(100) 10-20mer scan: `10_20mer_accepted` (accepted by eye),
    `10_20mer_candidates` (usable, to review) or discarded with a motif
    (overview, cut by the frame, unreadable, or a visual-review reason).
    `source` says who decided: `auto`, `validation_utilisateur` (the user) or
    `tri_assistant_aveugle` (the assistant's blind sort).
  - `benchmarks/chitosan_6mer_ag111_triage.tsv` holds one row per (NKN)2
    Ag(111) scan: `6mer_Ag111` or discarded with a motif (same sources).
  - `benchmarks/chitosan_k3n3_cu100_triage.tsv` holds one row per K3N3 scan:
    `K3N3_Cu100` or discarded with a motif (`auto` technical triage, then the
    assistant's visual review of the usable scans).
- To change a decision, edit the table, then rebuild:

  ```bash
  julia -t 4 --project=. scripts/grading/report_data_sets.jl --data data \
      --table benchmarks/chitosan_6mer_cu100_triage.tsv --table benchmarks/chitosan_10_20mer_targets.tsv \
      --table benchmarks/chitosan_10_20mer_cu100_triage.tsv --table benchmarks/chitosan_10_20mer_curated.tsv \
      --table benchmarks/chitosan_k3n3_cu100_triage.tsv --table benchmarks/chitosan_6mer_ag111_triage.tsv
  ```

  This rewrites `sets/` and `INDEX.tsv` (about 40 s). It refuses to run if a
  table does not match `raw/`.
- `INDEX.tsv` columns:
  - where: `raw_path`;
  - what: `sample`, `substrate`, `session`, `file`, `date`, `time`, `frame_nm`,
    `pixels`, `bias_v`, `sha256`;
  - decision: `status` (set name, `discarded`, `not_triaged` or `duplicate`),
    `motif`, `decided_by`, `note`.
- Run inputs under `results/` are relative links into `raw/`.
- Pass a set or a session folder with `--data-dir` (or `STMFIT_DATA_DIR` for
  `batch_full.jl`). Basenames must be unique within a run.

**Provenance.**

- The master copy of the (NKN)2 scans is the institute share
  `hive.fkf.mpg.de/esi/DATA/STM/STM_DATA/(NKN)2`, and `raw/NKN2` is an exact
  mirror of it (3,822 files, checked 2026-10-18).
- The 2024 sessions and `raw/10_20mer`, `raw/notes` are hard links to the
  originals in `/home/durif/Rebecca/data`, so they take one copy on disk.
- Substrate in `INDEX.tsv` comes from the session name (`Cu100`, `Ag111`); it
  stays empty for `10_20mer/CuLHe03262026_depo2`, whose name gives no facet.
- `raw/10_20mer` keeps the files of the original tree, including derived
  `.pkl`/`.npy`/`.pysxm` and one `- Copy` duplicate, listed as such. It is
  identical (names, sizes; 6503 files, checked 2026-10-22) to the share
  folder `STM_DATA/Chitosan_10_20mer`. The deposited compound is not
  documented in the files (empty header comments); see the journal,
  2026-10-22.
- The review sheets of the first triage pass are in
  `results/data_review/6mer_Cu100_first_pass_20261005/`.
- On Viper, the staged copies are temporary (cleaned 2026-11-18, only
  these kept): `/ptmp/<user>/stmfit/bench493_v1_inputs/raw` (493 6-mer
  scans), `/ptmp/<user>/stmfit/full146_v1_inputs/full146_raw/` (the 145-scan
  6-mer cohort) and `/ptmp/<user>/stmfit/app1020_inputs/raw` (440 10-20mer
  scans).

The manifests in `benchmarks/` hold external grading metadata only (quality
classes, expected counts, control sequences, triage). No fitting, selection
or assignment code reads them.

A new molecule:

```bash
mkdir data/<molecule>
cp /path/to/scans/*.sxm data/<molecule>/
julia --project=. scripts/calibration/measure_calibration.jl data/<molecule>/<clean_scan>.sxm
```

Then follow `docs/src/calibration.md` (Calibrating a new molecule).
