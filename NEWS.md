# manydist 0.5.2

## Breaking changes and new defaults

- `summary()` replaces `benchmark_comparisons()`. Use
  `pairs <- summary(result)` to retrieve the full, unrounded tibble of
  pairwise comparisons. The `metric` and `digits` arguments affect only
  the printed tables.
- In `all_dist_method_specs()`, use `preset` instead of `mode`. The default
  (`NULL`) generates custom combinations. Supply preset names or `"all"`
  for named presets, and include `"custom"` to add custom combinations.
  In grids and benchmark results, filter on `preset` instead of `spec_type`.
- In leave-one-variable-out (LOVO) results and plots, use
  `relative_distance` instead of `mad_normalized`. The calculation is
  unchanged.
- `benchmark_mdist()`, `lovo_mdist()` and `compare_lovo_mdist()` now skip
  multidimensional scaling by default. Set `mds = TRUE` to compute
  congruence and alienation.
- For custom distances, `mdist()` now defaults to `method_num = "none"`
  when `commensurable = TRUE` and `"std"` otherwise. The `"u_indep"` and
  `"u_mix"` presets also skip redundant standardization. Generated
  commensurable grids retain only `"none"` and `"pc_scores"`. Explicit
  choices remain available in `mdist()`, including `"range"`, which clips
  new values outside the training range.

## Distance construction and prediction

- The new `"u_dep_bw"` preset keeps the categorical dissimilarities of
  `"u_dep"` but scales the Manhattan distance across all retained whitened
  principal components as one block. Its mean over distinct training pairs
  equals the original number of numerical variables. Use `ncomp` or
  `threshold` to select components. For custom distances in `mdist()` and
  `step_mdist()`, combine `block_comm = TRUE` with `method_num = "pc_scores"`
  and `commensurable = TRUE`.
- In `mdist()` and `step_mdist()`, set `comm_eps` to a positive value to
  cap individual variable weights at `1 / comm_eps`. The default (`NULL`)
  leaves weights uncapped. The cap does not apply to a jointly scaled
  numerical block.
- The new `knn_dist()` predicts classes, class probabilities or numerical
  outcomes from precomputed test-to-training distances. Alternatively,
  supply training data and `new_data` to compute distances with `mdist()`.
  Use `response` to select the outcome column and `dist_args` to specify
  the distance.

## Diagnostics and benchmarking

- `all_dist_method_specs(methods = variants)` and `compare_lovo_mdist()`
  can share a list of distance specifications. Both preserve supplied
  names, use preset names for unnamed presets and assign labels such as
  `custom_1` to unnamed custom specifications.
- Benchmark summaries and heatmaps show each pair once, omitting the
  diagonal and empty margins. Adjusted Rand index heatmaps use a fixed
  colour scale from 0 to 1. Negative values retain their labels and use
  the low-end colour.
- In LOVO plots, `reorder = TRUE` ranks variables within each variable type.
- `print()` for `MDist` objects shows principal-component settings only
  when relevant and omits unset inertia thresholds.

## Bug fixes

- `mdist()` and `step_mdist()` now use only training observations to
  estimate commensurability weights, medians and interquartile ranges.
  Test observations no longer influence these estimates.
- Gower averages for new observations now use the number of original
  predictors, not the number of dummy columns. Fixed spurious zero
  test-to-training distances for `HLeucl` and `"hl"` with larger training sets.
- Corrected the weighting of indicator mismatches in `"st_dev"` and
  restored the scaling by the number of observed levels in `"mca"`.
  Commensurable `"mca"` distances now retain category-frequency adjustments
  instead of reducing to simple matching.
- Factors with a single observed training level now contribute zero in
  custom, Hennig-Liao and unbiased distances.
- Fixed nearest-neighbour indexing for a single test observation and
  probability output for a single outcome level.

## Dependencies

- Removed unused imports of `distances` and `readr` and unused suggested
  packages. `rsample` and `tune` are now optional.

# manydist 0.5.1

## Benchmarking and diagnostics

- Extended `benchmark_mdist()` to compare every pair of successful distance
  specifications using mean absolute distance differences, symmetric relative
  distance, multidimensional-scaling congruence, and alienation.
- Added optional clustering comparisons to `benchmark_mdist()`. Supplying
  `cluster_k` computes pairwise adjusted Rand indices for PAM, hierarchical,
  and/or spectral clustering; clustering is skipped when `cluster_k = NULL`.
- Added `benchmark_comparisons()` to extract the pairwise diagnostics stored in
  an `MDistBenchmark` result without recomputing the distances.
- Added an `autoplot()` method for `MDistBenchmark` objects, with annotated
  heatmaps for distance, geometry, and clustering-agreement diagnostics.

## Distance construction and recipe workflows

- Updated `step_mdist()` so response-aware specifications can obtain a single
  outcome directly from the recipe formula during preparation. The fitted
  response-aware profiles are reused when new data are baked, so assessment
  and test outcomes are neither required nor used.
- Added the `response_used` argument to `step_mdist()`, allowing response use to
  be disabled explicitly.
- Allowed `method_num` to override the default standardization of the
  `"euclidean"` preset for numerical-only data. In particular,
  `method_num = "none"` computes ordinary Euclidean distances on the original
  variables.

## Data

- Added `wdi_2022`, a documented snapshot of selected 2022 World Development
  Indicators for reproducible mixed-type distance examples.

## Documentation and testing

- Added focused tests for response-aware `step_mdist()` workflows and the
  pairwise benchmarking interface.
- Expanded the package website with task-oriented articles on distance
  construction, diagnostics and benchmarking, clustering, and
  nearest-neighbour workflows.

# manydist 0.5.0

## Major changes

- Expanded `manydist` from a package focused on mixed-type distance construction to a broader framework for distance-based learning with mixed-type data.
- Updated the package title and description to reflect support for distance construction, distance-based modelling workflows, variable-importance diagnostics, and clustering.
- Changed the package maintainer from Angelos Markos to Alfonso Iodice D'Enza.

## Distance construction

- Added a revised `mdist()` interface and documentation for mixed-type distance construction.
- Added support for additional mixed-type distance specifications and presets.
- Added response-aware distance construction tools for supervised mixed-type workflows.
- Added interaction-aware distance components for continuous-categorical relationships.
- Added helper infrastructure for preprocessing and applying mixed-type distance specifications consistently across training and new data.
- Added utilities for generating and benchmarking distance-method specifications.

## Distance-based learning workflows

- Added `step_mdist()` for integrating `manydist` distances into `recipes` and tidymodels workflows.
- Added `nearest_neighbor_dist()` and related prediction functions for nearest-neighbour models based on precomputed or manydist-generated distances.
- Added `pam_dist()` for partitioning around medoids using manydist dissimilarities.
- Added `spectral_dist()` and `spectral_from_dist()` for spectral clustering from distance matrices.
- Added support functions for converting distances to affinities and fitting distance-based clustering models.

## Variable importance and diagnostics

- Added `lovo_mdist()` for leave-one-variable-out diagnostics of distance matrices.
- Added `compare_lovo_mdist()` and `lovo_method_spec()` for comparing LOVO diagnostics across multiple distance specifications.
- Added congruence- and alienation-based diagnostics for comparing multidimensional scaling configurations.
- Added optional clustering-based LOVO diagnostics using PAM, hierarchical clustering, and spectral clustering.

## Data generation and benchmarking

- Added `gen_mixed()` and `generate_dataset()` for generating mixed-type example and simulation data.
- Added `benchmark_mdist()` for benchmarking distance specifications across datasets and method grids.
- Added `all_dist_method_specs()` and distance-method metadata helpers.

## Documentation

- Added documentation for the new modelling, clustering, LOVO, benchmarking, and recipe functions.
- Updated the package-level description and metadata for the `0.5.0` release.
- Removed CRAN-inappropriate development files, caches, and vignette outputs from the source build.
