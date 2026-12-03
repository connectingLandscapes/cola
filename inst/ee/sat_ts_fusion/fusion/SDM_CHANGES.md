# SDM pipeline changes

For the Shiny app maintainer: what changed in the inputs, outputs and
behaviour of the `sdm_*` scripts, and what the app needs to handle.

- **Compared against:** scaleosdm_gee commit `51d2251`, the version these
  scripts were copied from before the first sync (PR #1).
- **Current as of:** scaleosdm_gee `b52aee2` (1 Dec 2026). The newest
  changes are in the first section below.

The full history and the measurements behind each change are in `CLAUDE.md`
of the scaleosdm_gee repository (github.com/forest-rev/scaleosdm_gee,
private).

## Update, 1 Dec 2026: block-size check and accuracy across the mapped area

Three additions to the cross-validation report in `sdm_model_fitting.py`
(it, `spatial_cv.py` and `selection.py` changed). All are reporting only:
the exported model is the same with or without them, and is always
fitted to all the points.

How the three CV scores relate:

| | Predictors chosen on all points | Selection re-run per fold |
|---|---|---|
| Near the data (100 km blocks) | Blocked CV, `metric_blockcv` | Nested CV, `metric_nestedcv` |
| At map distances (matched blocks) | Map CV, `metric_mapcv` | not implemented |

Every CV scores the fitting procedure on part of the data, not the
exported model itself; the exported model is one more run of the same
procedure on all the points. Nested minus blocked shows how much
predictor selection inflates the scores; roughly the same correction
applies to map CV.

### 1. The 100 km block size is now checked

After blocked CV, fitting measures how far apart two held-out points must
be before their errors stop being alike (a Moran's I correlogram of the
CV residuals). If that distance is larger than `--cv_block_km`, held-out
points still share information with training points, and fitting prints
a warning. On the puma MODIS data the distance is 100 km, so 100 km
blocks are large enough and the default stays. The distance is
`cv_resid_autocorr_km` in the summary.

### 2. Map-representative CV (STEP 5b2)

The blocked CV above scores the model on points near other training
points. Most of a map is farther away: across the puma range, the median
location is 245 km from the nearest training point, and 81% are more
than 100 km away. Fitting now runs a second blocked CV whose blocks are
sized so held-out points are as far from the training points as the map
is. It samples 5,000 random points in the area the model will map, tries
block sizes from 50 to 1,200 km and keeps the best match (the approach of
the CAST R package, `knndm`).

The area comes from the new `--range_asset`. It defaults to
`{gee_assets}/{species}_iucn_range`, the same default as prediction, and
can be any polygon asset. If it doesn't exist, the step is skipped with a
note. It costs one small Earth Engine read and a few seconds.

Puma MODIS (2,876 points): 500 km blocks matched best.

| | ORSS | AUC |
|---|---|---|
| OOB | 0.75 | |
| Blocked CV, 100 km (near the data) | 0.56 | 0.70 |
| Map-representative CV, 500 km | 0.32 | 0.60 |

The gap between the last two rows shows how much the map's accuracy is
limited by where training data exist. It should narrow as more North
American training data are added.

### 3. How stable the selected predictors are (with `--nested_cv`)

Nested CV re-runs predictor selection in each fold, and the folds often
choose different predictors from the final model (they are heavily
correlated, so several sets predict about equally well).
`{model_id}_rf_importance.csv` now shows, for each final predictor:

- `nested_select_freq`: share of the 5 folds that chose it exactly.
- `nested_variable_freq`: share that chose the same variable at any
  scale. Scales often stand in for each other: on the puma embeddings
  test set, the top predictor (population, 10 km) was chosen at 10 km by
  1 fold of 5 but at some scale by all 5.

Low values mean another sample would likely pick other predictors, so
read importance and effect shapes by group (`_importance_groups.csv`)
rather than per predictor. The printout also lists predictors most folds
chose that the final model did not. Without `--nested_cv` the columns
are absent.

### New outputs

| File | Change |
|---|---|
| `{model_id}_cv_predictions.csv` | New columns `map_block`, `map_fold`, `map_cv_pred`: the map-representative split and its held-out predictions. |
| `{model_id}_rf_importance.csv` | With `--nested_cv`: new columns `nested_select_freq`, `nested_variable_freq`. |
| `{model_id}_rf_summary.csv` | New rows `cv_resid_autocorr_km`, `map_cv_range_asset`, `map_cv_block_km`, `map_cv_W_km`, `map_dist_median_km`, `map_share_over_100km`, `metric_mapcv`, `metric_mapcv_fold_mean`, `metric_mapcv_fold_sd`, `mapcv_*` metrics. |

### New argument

| Script argument | Wrapper argument | Default |
|---|---|---|
| `--range_asset` | `range_asset` | `NULL`: `{gee_assets}/{species}_iucn_range` |

### Comparing other methods on the map-representative split

Both splits depend only on point coordinates, presence/absence and a
fixed seed, never on the model, so any method can be scored on them.
Use `map_fold` in place of `fold` and compare against `map_cv_pred`; the
notes under "Comparing other methods on the same folds" below apply
unchanged. The map split also depends on the range polygon, so use the
same `--range_asset`.

### For the GUI

- **Pass the range asset the user predicts over** to
  `sdm_model_fitting_py(range_asset = ...)` as well, so both use the same
  area.
- **Show both CV scores**: `metric_blockcv` as accuracy near the training
  data and `metric_mapcv` as accuracy across the map.

## Update, 30 Nov 2026: fitting reports realistic accuracy, prefers cheaper predictors and explains effects

Three changes to `sdm_model_fitting.py`. It now imports three new files,
`spatial_cv.py`, `selection.py` and `interpret.py`, which are in this
folder (no Earth Engine calls in any of them). The conda environment
already has what they need (scikit-learn, scipy, matplotlib).

### 1. Spatially blocked cross-validation (reporting only)

The fit's accuracy so far was out-of-bag (OOB). Neighbouring occurrence
points share predictor values, so OOB is scored on points next to the
training points and overstates accuracy. Fitting now also splits the
points into square blocks (100 km by default), holds out whole blocks in
5 folds, and reports accuracy on the held-out blocks. The exported model
is unchanged. On the puma MODIS training set (2,876 points), OOB ORSS
0.75 against blocked-CV ORSS 0.56 (AUC 0.70).

Needs point coordinates in the training data. Fitting now keeps them when
loading from GEE; a cached `{model_id}_training.csv` from before 29 Nov
has none, so blocked CV is skipped with a note (delete the CSV to reload).

The optional **nested** blocked CV (`--nested_cv`) also re-runs variable
selection inside each fold, so the held-out blocks play no part in
choosing predictors. It's the most realistic estimate but makes fitting
about 5 times longer. Puma test set: OOB 0.82, blocked 0.72, nested 0.57.

### 2. Cheaper predictors when two are near-duplicates

Selection already dropped one of any two candidates correlated above
0.8. It now keeps the one that's cheaper to predict in GEE: a static
layer before the first imagery predictor, and for MODIS a 250 m metric
before the same metric smoothed at 1, 5 or 10 km. Tested on the puma
MODIS data: same accuracy (AUC within 0.003), and the changed selections
cost 39% less to predict on the test tile (measured, 1,470 vs 894
EECU-s). HLS and embeddings only get the static-first rule until their
costs are measured. Refits will therefore select slightly different
predictors from before; `--no_cost_tiebreak` gives the old behaviour.

### 3. Importance and effect curves (STEP 5d)

- **Importance is now measured on the held-out blocks** rather than the
  training rows, so it no longer rewards what the forest memorised.
  Predictors are also shuffled in groups, by theme (climate, terrain,
  land cover, human, vegetation index, embedding) and by scale. Group
  results are steadier than single predictors, which change between
  folds.
- **Effect curves (ALE)** show how presence probability changes across
  each predictor's range, for the final model and each fold model.
- **A one-word shape** per predictor (increasing, decreasing, peaked,
  U-shaped, mixed, flat) is reported only when at least 3 of the 5 fold
  models agree; otherwise it says `uncertain`.

Adds about 2 minutes on the puma MODIS data.

### New outputs in `--working_dir`

| File | Contents |
|---|---|
| `{model_id}_rf_importance.csv` | Changed: now sorted by `heldout_rank`. New columns `label` (e.g. "Mean temperature of wettest quarter, 10km"), `unit`, `theme`, `scale`, `heldout_importance`, `heldout_pct` (share of total), `heldout_importance_sd`, `heldout_fold_sd`, `ale_range`, `shape`, `shape_final`, `shape_agreement`. The training-row columns from 31 Oct are kept. |
| `{model_id}_importance_groups.csv` | Importance by `group_type` (feature, variable, theme, scale). |
| `{model_id}_ale.png` | Figure of the effect curves, most important predictor first, with readable names and units. |
| `{model_id}_ale.csv` | The curves' values (stored units; the figure converts e.g. WorldClim °C x 10 to °C). |
| `{model_id}_cv_predictions.csv` | Per point: block, fold, held-out and OOB predictions (and nested, if run). |
| `{model_id}_nested_cv_features.csv` | With `--nested_cv`: the predictors each fold chose. |
| `{model_id}_rf_summary.csv` | New rows: `cost_tiebreak`, `cv_*`, `metric_blockcv*`, `blockcv_*` and `oob_*` metrics, `metric_nestedcv*`, `heldout_importance_metric`, `heldout_importance_baseline`. |

All of these count as existing outputs that stop a refit under the same
model ID unless `--overwrite`.

### New arguments

| Script argument | Wrapper argument | Default |
|---|---|---|
| `--cv_folds` | `cv_folds` | 5 (0 skips blocked CV and held-out importance) |
| `--cv_block_km` | `cv_block_km` | 100 (checked from 1 Dec, see above) |
| `--nested_cv` | `nested_cv` | off / `FALSE` |
| `--no_cost_tiebreak` | `cost_tiebreak` | tie-break on / `TRUE` |

`sdm_model_fitting_py()` has the four new arguments (named, after
`categorical_threshold`); the GUI's three calls don't need to change.

### Comparing other methods on the same folds

`{model_id}_cv_predictions.csv` holds the train/test split. Each row is
one point, and `row` is its row in `{model_id}_training.csv` (checked on
the puma MODIS data: all 2,876 rows match by coordinates and presence).
For fold k, the test set is the points with `fold == k` and the training
set is all the others. To compare another method on the same split:

- **Use the training CSV that produced the fold file.** Reloading it from
  GEE can change the row order. With the same CSV, `--cv_block_km` and
  `--cv_folds`, the folds come out the same every time (fixed seed).
- **Variable selection used all points**, including each fold's test
  points. A method that uses the model's selected predictors
  (`{model_id}_selected_features.csv`) gets the same small advantage, so
  the comparison is consistent but every score is a little optimistic.
  For a strict comparison, fit with `--nested_cv`:
  `{model_id}_nested_cv_features.csv` then lists the predictors each fold
  chose from its training points alone. A method that selects its own
  predictors should also select within each fold's training points.
- **Score every method the same way** on the held-out rows, against
  `cv_pred` (or `nested_cv_pred`). AUC is the steadiest. ORSS depends on
  a threshold and is noisier, so if you use it, pick the threshold the
  same way for all methods.
- **For a single train/test split** rather than 5 folds, use fold 0 as
  the test set. Its scores vary more than the 5-fold average.

### For the GUI

- **Show the blocked-CV score** (`metric_blockcv` in the summary) as the
  model's accuracy, rather than OOB `metric_final`, which is optimistic.
- **A "nested CV (slower)" checkbox** in the fitting panels, passing
  `nested_cv = TRUE`.
- **After a fit, show `{model_id}_ale.png`**, plus a short table from
  `{model_id}_rf_importance.csv`: `label`, `heldout_pct`, `shape`.

## Update, 11 Nov 2026: each GEE task's cost is logged to a CSV

Extraction, the MODIS export and wall-to-wall already printed each task's
EECU-seconds, but only to the console. GEE keeps its task history for about
10 days, so the real cost of the June 2026 range-wide puma run can no longer
be recovered. Each script now appends one row per finished task to a CSV in
`--working_dir`. Failed tasks are included, because GEE charges for them
too.

| Script | Log file |
|---|---|
| `sdm_extraction.py` | `eecu_extraction_{species}_{source}_{scale}m_{model_id}.csv` |
| `sdm_modis_export.py` | `eecu_export_{species}_{source}_{scale}m_{year}.csv` |
| `sdm_wall_to_wall.py` | `eecu_prediction_{model_id}_{year}.csv` |

Columns: `logged_at`, `stage` (extraction, the export stage, or
`prediction_test`/`prediction_full`), `task`, `state`, `eecu_s`, `created`,
`started`, `finished`, `run_min`, `task_id`. Times are UTC. The log
accumulates across resumed runs, and each script ends by printing the
total logged so far, for example:

```
EECU log: DIR/eecu_prediction_m5_2025.csv (673 tasks, 41.20 EECU-h logged in total)
```

Tested on one wall-to-wall tile: the logged row matched GEE's own task
record exactly (63.68 EECU-s, same start and end times).

**New argument:** `--working_dir` on `sdm_modis_export.py` and
`sdm_wall_to_wall.py` (extraction already had it). It's optional and
defaults to the current folder. `sdm_modis_export_py()` and
`sdm_prediction_py()` gained `working_dir = NULL` (1 Dec) to pass it; NULL
keeps the current folder. For the GUI: pass the user's working folder, so
the logs land next to the other outputs. The app could also show the log total as the run's actual
cost, next to the estimate printed before launch.

### Your `ensure_folder(GEE_ASSETS)` edit, moved

Extraction and export still create the `--gee_assets` folder when it's
missing, but no longer when the script is imported. Two problems with the
import-time version:

- `--estimate_only` created the folder too, though an estimate should
  change nothing.
- On a project root such as the default `projects/geersprocessing/assets`,
  `ee.data.getAsset()` raises a `TypeError`, not an `EEException`, so the
  script crashed at start-up.

Now the folder is created along with the script's other output folders,
only when tasks are about to be launched. Project roots are skipped, since
they always exist (`grid.is_project_root()`). Checked: an
`--estimate_only` extraction pointed at a missing subfolder printed the
estimate and created nothing. Your `ensure_folder(path)` function itself
was replaced by the scripts' existing folder setup, which does the same
thing.

## Update, 31 Oct 2026: fitting saves variable importance

Fitting now writes `{model_id}_rf_importance.csv` to `--working_dir`,
next to the summary. Before this, permutation importance was only printed
to the console, so no record was kept. The file has one row per selected
predictor, most important first:

| Column | Meaning |
|---|---|
| `rank` | 1 = most important |
| `feature` | predictor name |
| `importance` | mean drop in the fit metric (ORSS for presence/absence) when the predictor is shuffled, over 10 repeats |
| `importance_std` | SD of that drop over the repeats |
| `importance_pct` | share of the total (negative values counted as 0) |
| `impurity_importance` | the random forest's built-in importance, for comparison |

The importance is measured on the training data, so use it to rank
predictors rather than as an absolute effect size. (Superseded 30 Nov
2026: see the held-out importance above.) The two measures can
disagree: in the puma MODIS model, elevation and bio06 rank 2nd–3rd by
impurity but 11th–13th by permutation, probably because correlated climate
predictors stand in for them.

The new file is also one of the outputs that stop a refit under an existing
model ID (unless `--overwrite`).

For the GUI: you may want to show this table, or a bar chart of
`importance_pct`, after a fit finishes. No arguments changed.

## Update, 21 Oct 2026: fitting and prediction fail loudly

These changes respond to the `m4` run of 20 Oct. Wall-to-wall warned that
the model had no `predictor_source`, `fill_values` or `gap_years`, and its
feature list included `yyyy`.

### Refitting under an existing model ID now stops at the start

- **What went wrong.** GEE export tasks can't overwrite an existing asset:
  the task fails and the old asset stays. Fitting started its three exports
  (classifier, tree strings, selected features) without checking them. So
  refitting `m4` left the previous fit's assets in GEE, and wall-to-wall
  predicted with the old model, while the new `.pkl` sat on disk.
- **Now:** before fitting, the script checks for this model's outputs: the
  three GEE assets and the local `_rf_final.pkl`, `_selected_features.csv`,
  `_rf_sizing.csv` and `_rf_summary.csv`. If any exist, it stops straight
  away with a list of them. The cached `_training.csv` doesn't count,
  because fitting reuses it.
- **To refit deliberately:** pass `--overwrite` (`overwrite = TRUE` in
  `sdm_model_fitting_py()`). It deletes the old GEE assets just before
  exporting the new ones.
- **Fitting waits for its exports** and prints `OK` or `FAIL` for each. If
  any fails, the script exits with an error after saving the local outputs,
  so the GUI can tell the fit isn't usable for prediction yet.

For the GUI: a user who re-runs a fit with the same model ID now gets the
"already been fit" message. You may want an "overwrite" checkbox on the
fitting panels, passed as `overwrite = TRUE`.

### Prediction checks the model's predictors before starting

`m4` listed `yyyy` as a predictor. That's a column of the occurrence data
which the extraction of the time copied into the training tables. The
predictor stack can't build it, so every tile would have failed.
Wall-to-wall now checks this once, before the cost estimate (so
`estimate_only` shows it too). It stops with a message to re-extract with
the current scripts and refit.

### Your suggestions

- **Keep the gap-fill layers:** `--keep_intermediate` on
  `sdm_modis_export.py` (`keep_intermediate = TRUE` in
  `sdm_modis_export_py()`). It keeps the annual, merged and gap-filled
  assets in `{BASE_FOLDER}/temp` instead of deleting each once the next
  step has used it. It's off by default because of storage: on the 2° test
  tile these took 173 MB against 7 MB for the metrics, which would be about
  115 GB or more for the puma range. Re-running a stage still works with
  them kept (tested).
- **Don't train if the outputs exist:** covered by the check above, for both
  the GEE assets and the local `.pkl`/`.csv` files.
- **`tile_degrees = 0`** in export and prediction (and
  `sdm_cost_estimate.py`) means "choose from the scale": 2° at 250 m, 0.25°
  at 30 m, 0.1° at 10 m. In prediction, `NULL` works the same way. When
  prediction uses exported metrics, export and prediction must still end up
  with the same tile size; passing 0 to both does that.

### Also fixed

A relative `--working_dir` made fitting write its outputs one folder too
deep (`out/out/...`), because it changes into that folder after building
the paths. The GUI passes absolute paths, so it wasn't affected.

## New default run sequence

The MODIS export step is now optional. Wall-to-wall computes the imagery
predictors itself for every source; in testing that was cheaper and gave the
same predictions. Most runs only need three steps:

```
python sdm_extraction.py    --species S --model_id M --run_mode full --working_dir DIR [--column_train presence] [--predictor_source modis] [--scale 250]
python sdm_model_fitting.py --species S --model_id M --working_dir DIR [--predictor_source modis] [--scale 250]
python sdm_wall_to_wall.py  --species S --model_id M --target_year Y --run_mode full
```

Run the export (`sdm_modis_export.py`) only when two or more models will map
the same species and year, and then pass `--use_exported_metrics` to
wall-to-wall. For puma range-wide with MODIS, the estimates are:

- **Without export:** ~46 EECU-hours, ~47 h wall-clock.
- **With export:** ~66 EECU-hours, ~3.5 days wall-clock.

The GUI currently still runs the export steps and passes
`use_exported_metrics = TRUE`.

## Changes the app must handle

### Two scripts renamed

Both now handle every imagery source, so "modis" was dropped from their
names. The export script keeps its name because it only exports MODIS.

| Before | Now | Where cola refers to it |
|---|---|---|
| `sdm_modis_extraction.py` | `sdm_extraction.py` | default `pyscript` of `sdm_modis_extract_py()`, `R/cola_fun.R` |
| `sdm_modis_wall_to_wall.py` | `sdm_wall_to_wall.py` | default `pyscript` of `sdm_modis_prediction_py()`, `R/cola_fun.R`; path in `inst/app/app.R` |
| `sdm_modis_export.py` | unchanged | — |

The scripts now import three helper modules, `predictors.py`, `grid.py` and
`cost.py`, which must sit in the same folder as the scripts.

### Output lines containing `%` broke `catandcapt()` (fixed in PR #1)

`catandcapt()` echoed each Python output line with `sprintf(line)`. R's
`sprintf()` errors on a bare `%` ("too few arguments" or "unrecognised format
specification"; checked in R 4.5.3), so console output stopped at the first
such line. The scripts print percentages in several places, including every
cost estimate, so they keep their `%` signs. The fix is on the R side:

```r
msg <- line      # was: msg <- sprintf( line )
```

### Removed command-line arguments

Passing any of these to a script stops it with "unrecognized arguments". The
R wrappers still accept them, so existing calls keep working: they report
them as unused and don't pass them on.

| Script | Removed | Instead |
|---|---|---|
| `sdm_extraction.py` | `--min_year` `--max_year` `--target_scale` `--point_buffer` | Use `--scale` (the wrapper maps `target_scale` to it). Years are checked against the source's data coverage. |
| `sdm_modis_export.py` | `--min_year` `--max_year` `--crs` | Nothing; fixed internally. |
| `sdm_wall_to_wall.py` | `--min_year` `--max_year` `--crs` `--scale` | Source and scale are read from the trained model. |

`--working_dir` and `--column_train` on extraction still work as the app
passes them (see below).

### GEE folder and log names include source and scale

For MODIS at the default 250 m the tag is `modis_250m`. The new scripts don't
find existing folders under the old names. Those folders predate the October
2026 consistency fixes, so regenerate them rather than renaming them.

| What | Before | Now |
|---|---|---|
| Training data (extraction output, fitting input) | `{species}_SDM_modis_exports_{model_id}` | `{species}_SDM_{source}_{scale}m_exports_{model_id}` |
| Exported MODIS metrics (optional step) | `{species}_SDM_modis_{year}/metrics` | `{species}_SDM_modis_250m_{year}/metrics` |
| Extraction resume log | `{working_dir}/completed_batches_{species}_{model_id}.txt` | `{working_dir}/completed_batches_{species}_{source}_{scale}m_{model_id}.txt` |
| Extraction task names | `SDM_MODIS_{species}_{year}_bNN` | `SDM_{SOURCE}_{species}_{year}_bNN` (unchanged for MODIS) |

These are unchanged:

- the GEE model assets `{model_id}_RF_classifier`, `_RF_classifier_strings`
  and `_selected_features`
- the prediction folder `{model_id}_prediction_{year}` and the prediction
  tile names
- the local `.pkl` and `.csv` file names from fitting

### Wall-to-wall no longer reads exported metrics by default

If the app runs the export and wants wall-to-wall to use it, pass
`--use_exported_metrics` (`use_exported_metrics = TRUE` in the wrapper).
`--metrics_folder` now works only together with that flag. The flag is
refused for HLS and embedding models, which have no export step.

### Extraction stops early on bad occurrence data

In each of these cases extraction exits with code 1 before any task starts,
with a message the app should show to the user:

- **Years outside the source's coverage.** Previously years before
  `--min_year` were silently dropped and years after `--max_year` were
  clamped. Now the out-of-range years and their point counts are listed.
- **Missing response column.** If the `--column_train` column isn't on the
  occurrence asset, the message lists the properties the asset does have.
- **Years that aren't whole numbers, or are missing.** Years stored as
  decimals such as `2019.0` are fine and are converted automatically.

### `--run_mode single` picks points differently

It used to select points by the occurrence asset's `batch` property. It now
takes the n-th group of `--batch_size` points in `--batch_year`, which is the
same group full mode builds for that batch number.

### Wall-to-wall test mode runs one tile

It used to run `test_costa_rica_{d}deg` and `test_costa_rica_south_{d}deg`.
Now it runs only `test_costa_rica_{d}deg`; tiles smaller than 1° use
`test_costa_rica_inland_{d}deg` instead.

### Console messages changed

This only matters if the app parses script output.

- Emoji markers are plain words: ✅ → `OK`, ❌ → `FAIL`, ⚠️ → `WARNING`.
- Extraction prints `OK <task> -- N rows, X EECU-s`. When a batch wrote
  fewer rows than expected, it prints `SHORT <task> -- n/N`.
- Every launching script prints a cost-estimate table before it starts any
  task.
- Wall-to-wall prints a `Gap-fill:` line. It warns when a model predates
  the `gap_years` or `fill_values` records.

## Ivan's edits, now in the scripts

The edits made to cola's copies are now part of the scripts themselves, so
updating the copies keeps them.

- **`--working_dir` on extraction.** The resume log goes in this folder,
  which is created if missing. It's optional and defaults to the current
  directory. Fitting also creates its `--working_dir` if it doesn't exist.
- **`--column_train` on extraction.** This is the response column; it can
  also be given as `--target_col`, matching fitting, and defaults to
  `presence`. Only `year` and this column are copied from the occurrence
  asset into the training data. Fitting treats every other numeric column
  as a candidate predictor, so this keeps user properties such as animal
  IDs or counts out of the model.
- **Whole-number years.** The `int()` casts are now a check on every
  occurrence year, described under "Extraction stops early" above.
- **`%` signs in printed output.** These were not removed from the scripts;
  `catandcapt()` was fixed instead (see above).

## New options

All are optional. Apart from the in-memory default above, the defaults
reproduce the old MODIS 250 m behaviour.

- **`--predictor_source`** (extraction and fitting; `predictor_source` in
  the wrappers): one imagery source per model. Static predictors are always
  included. The options are:
  - `modis` (default): 250 m, 2001+
  - `hls_l30`: 30 m, 2013+
  - `hls_s30`: 30 m, 2016+
  - `embed` (Google Satellite Embedding): 10 m, 2017–2025
- **`--scale`** (extraction, fitting and export): defaults to the source's
  native resolution and can only be coarser. Source and scale must match
  between extraction and fitting; wall-to-wall reads both from the model.
- **`--estimate_only`** (extraction, export and wall-to-wall;
  `estimate_only` in the wrappers): prints the cost and exits without
  starting tasks.
- **`sdm_cost_estimate.py`**: estimates the whole pipeline before anything
  runs: EECU-hours, task count, wall-clock and share of monthly quota. It
  also takes `--use_exported_metrics`.
- **`--tile_degrees`** (export and wall-to-wall): accepts fractions. By
  default it's chosen from the scale (2° at 250 m, as before).

## Output contents

| Output | Change |
|---|---|
| Training data (GEE tables, local CSV) | Only `year` and the `--column_train` column are carried over from the occurrence asset. New columns `predictor_source`, `scale` and `gap_years`. HLS and embeddings have different predictor columns: monthly HLS indices, bands A00–A63, and suffixes such as `_30m` and `_10m`. MODIS 250 m column names are unchanged. |
| `{model_id}_selected_features.csv` | New `fill_value` column. |
| `eecu_*.csv` logs | New files (11 Nov 2026): measured EECU-s and run times per GEE task, in `--working_dir`. |
| `{model_id}_rf_importance.csv` | New file (31 Oct 2026): permutation and impurity importance of the final model's predictors. |
| `{model_id}_rf_summary.csv` | New rows `predictor_source`, `scale` and `gap_years`. The SEDI sign is corrected, so older summaries report SEDI with the wrong sign. |
| `_selected_features` GEE asset | New properties `predictor_source`, `scale`, `gap_years` and `fill_values` (JSON). |
| Prediction tiles | Unchanged format: one float band, `suitability`, with ocean and water masked. |

## Values changed

Predictor values differ from older runs, because:

- extraction gap-fill bugs were fixed
- the Aqua product is now 250 m
- training samples on the prediction grid
- tile edges are handled better

Regenerate models and predictions made before 6 October 2026 rather than
mixing them with new ones.

## For the GUI, later (listed with PR #1)

- **Unused inputs:** the year ranges (`*_yy`), CRS (`*_crs`), point buffer
  (`*_pbuffer`) and prediction scale (`in_eepre_scale`) no longer do
  anything.
- **Scale and source:** the scale inputs allow 90 m, but MODIS can't go
  below 250 m (the script stops with a message). Using HLS or embeddings
  would need a `predictor_source` selector.
- **Export steps:** these are optional now. Prediction can compute the
  metrics itself (`use_exported_metrics = FALSE`), which costs less for a
  single model: about 41 vs 62 EECU-h for puma range-wide. If the GUI drops
  the export steps from its default flow, it should pass `FALSE`.
- **Standalone fitting panel:** it has no scale input, so it assumes the
  native 250 m. That matches the extraction panel's default.
