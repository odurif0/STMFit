# Runbook

How to run the promoted method, verify a run, grade it on the 6-mer benchmark,
and apply it to unknown 10–20mers. Cohort runs belong on the MPCDF cluster
(Viper). Local execution is for single-file checks and tests.

## Scientific constraints

- No expected N, target N, sequence or class count inside fitting, selection,
  assignment, thresholds, abstention or calibration. Benchmark manifests and
  `NKNNKN` are read only by grading scripts.
- The 1D fit is diagnostic only (`--skip-1d` is the default).
- Configs are frozen for a promoted run. A change is a new, declared experiment
  with a journal entry. It is graded once, without retuning after the grade.
- Keep suspicious 10–20mer images in the cohort and flag them; do not exclude
  them silently.

## Data

Raw `.sxm` files are not tracked ([data/README](https://github.com/odurif0/STMFit/blob/main/data/README.md)).
The 6-mer benchmark cohort is 146 raw scans; 145 of them have a confirmed
count of 6 (`benchmarks/chitosan_6mer_counting_confirmed.toml`), and the
control sequence `NKNNKN` is encoded `010010`
(`benchmarks/chitosan_240817_unit_sequences.tsv`). All data live in the
untracked `data/` folder ([data/README](https://github.com/odurif0/STMFit/blob/main/data/README.md)):
one copy of every raw file in `data/raw/`, working sets as links in
`data/sets/` (the cohort is `data/sets/6mer_Cu100_benchmark/`), and
`data/INDEX.tsv` with every scan and its decision. The sets and the index are
rebuilt from the tables in `benchmarks/` by `scripts/grading/report_data_sets.jl`. On
Viper, the staged cohort is `/ptmp/<user>/stmfit/full146_v1_inputs/full146_raw`
(symlinks, unique basenames).

## Run the promoted method on Viper

The Slurm script `hpc/run_molecule_consensus.sbatch` defaults to the promoted
configs and the tracked molds. Viper sets `SBATCH_EXPORT=NONE`, so pass every
variable on the `sbatch` command line.

```bash
# local: sync the committed tree (+ the ignored Manifest.toml) to a new directory
C=$(git rev-parse --short HEAD); D=/u/<user>/code/STMFit_$C
git ls-files > /tmp/files.txt && echo Manifest.toml >> /tmp/files.txt
rsync -a --files-from=/tmp/files.txt ./ viper:$D/

# on the login node: instantiate only (compute nodes have no internet)
ssh viper "cd $D && /viper/u1/<user>/software/julia-1.13.2/bin/julia --project=. \
    -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'"

# dry-run, then one submission
ssh viper "cd $D && J=/viper/u1/<user>/software/julia-1.13.2/bin/julia \
  IN=/ptmp/<user>/stmfit/full146_v1_inputs OUT=/ptmp/<user>/stmfit/run_$C && \
  STMFIT_PROJECT_DIR=\$PWD STMFIT_INPUT_DIR=\$IN STMFIT_OUTDIR=\$OUT JULIA_BIN=\$J \
    bash hpc/run_molecule_consensus.sbatch --dry-run && \
  sbatch --no-requeue --time=04:00:00 --output=\$OUT-%j.log \
    --export=NONE,STMFIT_PROJECT_DIR=\$PWD,STMFIT_INPUT_DIR=\$IN,STMFIT_OUTDIR=\$OUT,JULIA_BIN=\$J \
    hpc/run_molecule_consensus.sbatch"

# poll, then fetch everything back (/ptmp is temporary)
ssh viper "squeue -u <user>"
rsync -a viper:/ptmp/<user>/stmfit/run_$C results/ && rsync -a "viper:/ptmp/<user>/stmfit/run_$C-*.log" results/
```

Optional variables: `STMFIT_RAW_SUBDIR` (default `full146_raw`),
`STMFIT_COUNT_CONFIG`, `STMFIT_ASSIGNMENT_CONFIG`, `STMFIT_TEMPLATES`, and
`STMFIT_SELECTED_SUMMARY` (reuse per-scan counts; development only). The
full146 run takes about 1.5 h on 4 CPUs (MaxRSS about 5 GB). Long chains
count more slowly. With `--cpus-per-task=64 --mem=120000MB` and
`config/chitosan_unified_hybrid_exact.toml`, the 255 accepted 10–20mer scans
take 19 min (2026-12-16; 3 h 23 before). The promoted
`config/chitosan_converged.toml` fits from 32 starts and is slower: ask for
`--time=04:00:00`.
The 39 K3N3 scans took 23 min on 16 CPUs of the small partition with
`STMFIT_COUNT_SHARDS=16` (2026-12-11), when a whole node was estimated 5.5 h
away: check `sbatch --test-only` and prefer a smaller shape that backfills.

## Verify and grade

After fetching the complete run, check integrity and grade outside the method:

```bash
julia --project=. scripts/grading/grade_consensus_run.jl --run results/run_<C> \
    --outdir results/grade_<C> --data-dir data/sets/6mer_Cu100_benchmark \
    [--profile name=other_predictions.tsv ...]
```

The script first runs label-free checks (cohort, counts per stage, consensus
rules, fusion integrity, raw hashes). Any failure stops it before grading.
It then filters predictions to the 145 benchmark scans and writes:

- `units/report.md`, `units/summary.tsv`: full145 own-N unit grade for the final
  (`final`) and per-scan (`per_scan`) calls, plus any `--profile`;
- `counts_final.tsv`, `counts_per_scan.tsv`: count grades (exact and ±1);
- `uncertainty/`: the grade by molecule (each molecule counted once, the
  primary figures) and by session, with 95% bootstrap intervals over
  molecules (`report.md`, `molecules.tsv`, `sessions.tsv`, `scans.tsv`);
- with `--data-dir`, `plots/`: one image per molecule sorted by benchmark
  outcome:
  - `1_all_exact/`;
  - `2_N_exact_calls_wrong/` (wrong lobes circled);
  - `3_N_wrong/`;
  - `4_not_in_benchmark/`.

  Each plot carries the truth in its title; `plot_annotations.tsv` holds the
  categories. This sorting reads labels and exists only in the grading step;
  a run's own `plots/` is label-free.

Expected for the promoted method (decoupled supports, job 12380719): final
776/870 correct, 85/145 exact chains, 865/870 classified, 89 errors; counts
137/145 exact, 145/145 within one; per-scan calls 694/25/860/166. The
legacy-support run gave 771/88/865/94. Identical runs must be identical byte
for byte, except paths and logs.

A promotion needs a fresh raw run from a committed source, frozen configs,
passing verification, and a complete comparison (counts, correct, exact
chains, errors, abstentions) with no measure regressing. Compare runs by
molecule, paired, with intervals (user, 2026-10-26):

```bash
julia --project=. scripts/grading/report_grade_uncertainty.jl \
    --entry old=results/grade_<A>,results/run_<A> --entry new=results/grade_<C>,results/run_<C> \
    --manifest benchmarks/chitosan_6mer_counting_confirmed.toml --outdir results/compare_<A>_<C>
```

A difference whose interval contains 0 is within the molecule-to-molecule
variation of the benchmark. The decoupled
supports are the one exception so far: the user adopted them after the grade
(exact chains 88 → 85, errors 94 → 89) for their long-chain counts.

## Counting only

```bash
julia -t 4 --project=. scripts/pipeline/batch_full.jl 146 --config config/chitosan_converged.toml \
    --data-dir RAW_DIR --outdir results/counting_<tag> --skip-1d
julia --project=. scripts/grading/grade_chitosan_benchmark.jl \
    --manifest benchmarks/chitosan_6mer_counting_confirmed.toml \
    --results results/counting_<tag>/summary_overlap060_hard.tsv \
    --column N_selected --out results/counting_<tag>/grade.tsv
```

Fresh per-scan counting on the capped support gives 126/145 exact and 145/145
within one (legacy support, `config/chitosan.toml`: 123 and 143). The
historical 129/145 comes from a saved summary that fresh runs do not
reproduce ([journal](journal.md)).

## Unknown 10–20mer application

0. Triage the raw scans (done for the Cu(100) 10–20mer tree on 2026-10-21):
   `scripts/data/catalog_sxm_candidates.jl` for the technical status, then
   `scripts/grading/report_candidate_review.jl --profile 10_20mer` for the
   review page of the usable scans (decisions go to
   `benchmarks/chitosan_10_20mer_cu100_triage.tsv`). The working set is
   `data/sets/10_20mer_curated` (19 scans the experimenters selected,
   `benchmarks/chitosan_10_20mer_curated.tsv`, 2026-10-22); the bulk
   candidates are mostly unusable.
1. Collect repeat-scan candidates of the target molecules (headers only):
   ```bash
   julia --project=. scripts/data/collect_repeat_scans.jl --targets targets.txt \
       --raw-root RAW_TREE --config config/molecule_consensus.toml --outdir NEW_DIR
   ```
2. Run the method unchanged: the promoted `config/chitosan_converged.toml`
   is the default of `hpc/run_molecule_consensus.sbatch` for both data sets
   (since 2026-12-16). The run
   ends with its quality page, `qc/report.md`. Only registration decides which candidates are the same molecule.
3. Check integrity with `scripts/grading/grade_consensus_run.jl --run DIR --verify-only`.
   There is no grade, because there are no labels.
4. Read `chain_report.tsv`, `assignment/review_queue.tsv`, the maps in
   `assignment/plots/` and the fusion parameters.

**Status (job 12023144, 25 targets + 109 repeat candidates).** 99 consecutive
pairs are linked and 17 counts change. For the 12 manually read targets, the
mean |N − N_manual| is 1.33. Two long chains fail badly (`251206_013`:
4 lobes, manual 12; `260220_083`: 2, earlier production 9). Their axial
support is truncated because the support baseline (10% quantile of the axial
profile) lands on the molecule when the chain fills most of the profile; a
curved centreline does not change this (prototype, 2026-09-30). The fusion fit
gives θ0 = 0.45, so per-scan calls are inconsistent across repeat scans.
**These outputs are not chemically validated.** A length-invariant support
baseline and consistent per-scan assignment on long chains are prerequisites
([journal](journal.md)).

**Benchmark-free checks (2026-10-25).** Without labels, three questions can
still be asked of a 10–20mer run. Do the counts reproduce across the repeat
scans of one molecule (`report_unit_reliability.jl`, count table: 18 of 65
molecules differ by more than 2 units)? Does the per-unit signal repeat more
than in a fixed-sequence control (variance components against the 6-mer: it
does not)? Is a unit's call stable across 6-mer training subsets
(`report_training_stability.jl`, then `list_application_sequences.jl`: one call
in five moves)? Read every application sequence with its robustness string. A
robust call is a call the method repeats, not a verified K or N. On the KKKNNN
control the brighter class marks the second unit from each end, whatever its
type, so a call is a position in the chain. What a 10–20mer run measures is the
length and the unit positions: `list_application_lengths.jl` lists them per
molecule, with the spread over the repeated scans. They are not the length
distribution of the sample: the image selection favours short, unfolded chains
(journal, 2026-12-15).

## Tests

```bash
julia --project=. test/runtests.jl          # every test, end-to-end run included
julia --project=. test/runtests.jl --fast   # without the end-to-end run
```

`test_cc_mold_native.jl --real-cubes CUBE0 CUBE1 FRAME0 FRAME1 NEW_DIR` also
compares the native mold builder with the Python reference
(`test/reference/cc_mold_builder.py`) on the real DFT cubes.

## Other tools

| Script | Purpose |
|---|---|
| `scripts/tools/inspect_one_file.jl FILE.sxm` | Circular vs elliptical 2D fits and plots for one scan |
| `scripts/calibration/measure_calibration.jl SCAN.sxm` | Apparent width/spacing audit (no config written) |
| `scripts/pipeline/validate_unit_predictions.jl`, `scripts/pipeline/summarize_unknown_unit_qc.jl` | Prediction integrity and review queue |
| `scripts/data/catalog_sxm_candidates.jl --roots DIR[,DIR] ... --outdir NEW [--exclude TSV] [--copy-to CENTRAL]` | Technical triage of raw scans (no fit, no label), contact sheets, deduplicated central folder |
| `scripts/grading/report_benchmark_candidates.jl --catalog TSV --count-config TOML --outdir NEW` | Grading side: usable scans not yet in the benchmark, with review sheets |
| `scripts/grading/report_benchmark_triage.jl --catalog TSV ... --count-config TOML --sheets NEW` | Grading side: fixed-scale review sheets for the visual triage |
| `scripts/grading/report_candidate_review.jl --data data --triage TSV --outdir NEW [--suggestions TSV] [--profile 6mer\|10_20mer]` | Grading side: local review page (cards grouped by molecule, decision export) for 6-mer benchmark candidates or 10–20mer application scans |
| `scripts/grading/report_data_sets.jl --data data --table TSV ...` | Grading side: rebuild `data/sets/` and `data/INDEX.tsv` from the decision tables |
| `scripts/grading/search_reference_cohort.jl --protocol TOML --mode nested\|final\|null\|report\|sealed --outdir NEW` | Grading side, campaign B: reference cohort of a frozen assignment chosen by its benchmark score (`benchmarks/reference_cohort_search_v1.toml`, multistart `_v2.toml`; Viper: `hpc/run_reference_cohort_search.sbatch`) |
| `scripts/pipeline/build_frozen_assignment.jl --run RUN --config TOML --out MODEL.tsv`, `scripts/pipeline/apply_frozen_assignment.jl --run RUN --model MODEL.tsv --config TOML --outdir NEW` | Campaign A: build a fully frozen, label-free assignment model on a reference run, and apply it unchanged to any run ([Pipeline](pipeline.md)) |
| `scripts/grading/grade_frozen_assignment.jl --run RUN --config TOML --outdir NEW [--other-run RUN2]` | Grading side, campaign A: held-out 2024 sessions, 2024 → 2025 transfer, invariance across runs |
| `scripts/data/decide_scan_quality.jl --catalog TSV --config config/scan_quality.toml --out TSV`, `scripts/data/score_scan_quality.jl ... --out SCORE_TSV` | Label-free image-quality decision and frozen quality score per scan (campaigns Q and E); `scripts/grading/report_scan_quality.jl` and `report_elite_selection.jl` compare them with the human triage |
| `scripts/data/check_track_integrity.jl --run RUN --data-dir RAW --outdir NEW` | Label-free metadata and tip-position integrity of every molecule track (sessions, time gaps, absolute centroid and axis spread, count range) |
| `scripts/data/report_unit_reliability.jl --run NAME=RUN [--run ...] [--raw NAME=RAW] [--control NAME] --outdir NEW` | Label-free reliability of per-unit signals over repeated scans (variance components, bootstrap over molecules, count reproducibility), with a fixed-sequence run as negative control (campaign R) |
| `scripts/grading/report_contrast_ceiling.jl --run NAME=RUN --outdir NEW [--control 010010]` | Grading side: reading ceiling of K against N from one lobe signal on the control (reads the control sequence) |
| `scripts/grading/report_training_stability.jl --run6 RUN --run-app RUN --config TOML --manifest TOML --quality TSV --outdir NEW` | Grading side, campaign D: dependence of the frozen assignment of an application run on the 6-mer training subset (20 models); writes `application_calls.tsv` |
| `scripts/data/list_application_sequences.jl --calls application_calls.tsv --outdir NEW [--model full] [--scans TSV]` | Label-free: application sequences with the robustness of every unit over the models of campaign D |
| `scripts/data/list_application_lengths.jl --run RUN --outdir NEW` | Label-free: one row per molecule of an application run (consensus tracks of one molecule merged by position), with its count, the spread of the per-scan counts, its contour length with SD over the scans, and a repeat status (`repeated`, `spread`, `few_scans`) |
| `scripts/pipeline/report_run_qc.jl --run RUN --data-dir RAW --outdir NEW [--control-run CONTROL_RUN]` | Label-free quality page of a run (cohort, count reproducibility and split halves, track integrity, positions, fusion and uncertain calls; with a control run, brightness and shape variance against it). The pipeline writes it to `qc/` |
| `scripts/data/replay_count_policy.jl --run RUN --config TOML --outdir NEW [--data-dir RAW]`, `scripts/grading/report_count_variants.jl --counts variant_counts.tsv --manifest TOML --outdir NEW` | Campaign K: offline replay of the per-scan count layers (robust-AICc guard, support midpoint) on or off, consensus and split halves; exact N of each variant by molecule with paired intervals |
| `scripts/pipeline/select_joint_count.jl --run RUN --data-dir RAW --outdir NEW [--scores DIR]` | Campaign J, stage 1 (not adopted): joint count of a molecule's repeated scans from the per-scan GCV curves (`<scan>/ell_scores.tsv`, `circ_scores.tsv` of the counting run), with split-half agreement |
| `scripts/pipeline/report_position_repeatability.jl --run RUN --data-dir RAW --outdir NEW` | Label-free lobe-position repeatability across repeated scans ([Pipeline](pipeline.md)) |
