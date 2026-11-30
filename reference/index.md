# Package index

## Preprocessing

Regularise and clean raw ESM time series.

- [`resample_timeseries()`](https://dominiquemakowski.github.io/experdyn/reference/resample_timeseries.md)
  : Resample and Interpolate Irregularly Sampled ESM Time Series

## Dimension reduction

Run a multilevel factor analysis (EFA) for longitudinal data.

- [`fa_multilevel()`](https://dominiquemakowski.github.io/experdyn/reference/fa_multilevel.md)
  : Multilevel Exploratory Factor Analysis

## Embedding

Reconstruct the attractor via Takens delay-embedding.

- [`estimate_embedding_parameters()`](https://dominiquemakowski.github.io/experdyn/reference/estimate_embedding_parameters.md)
  : Estimate Optimal State-Space Embedding Parameters
- [`make_statespace()`](https://dominiquemakowski.github.io/experdyn/reference/make_statespace.md)
  : Build Multivariate State-Space Embedding

## Complexity measures

Quantify the complexity and recurrence structure of state-space
trajectories.

- [`compute_mvsampen()`](https://dominiquemakowski.github.io/experdyn/reference/compute_mvsampen.md)
  : Compute Multivariate Sample Entropy per Participant
- [`compute_rqa()`](https://dominiquemakowski.github.io/experdyn/reference/compute_rqa.md)
  : Compute Recurrence Quantification Analysis per Participant

## Visualisation

Plot state-space attractors and recurrence plots.

- [`plot_statespace()`](https://dominiquemakowski.github.io/experdyn/reference/plot_statespace.md)
  : Plot Embedded State Space in 2D
- [`plot_rqa()`](https://dominiquemakowski.github.io/experdyn/reference/plot_rqa.md)
  : Plot Recurrence Plots Faceted by Participant or Series

## Print methods

S3 print methods for experdyn objects.

- [`print(`*`<experdyn_embedding>`*`)`](https://dominiquemakowski.github.io/experdyn/reference/print.experdyn_embedding.md)
  :

  Print method for `experdyn_embedding` objects

- [`print(`*`<experdyn_fa_multilevel>`*`)`](https://dominiquemakowski.github.io/experdyn/reference/print.experdyn_fa_multilevel.md)
  : Print an experdyn_fa_multilevel object

- [`print(`*`<experdyn_mvsampen>`*`)`](https://dominiquemakowski.github.io/experdyn/reference/print.experdyn_mvsampen.md)
  :

  Print method for `experdyn_mvsampen` objects

- [`print(`*`<experdyn_resampled>`*`)`](https://dominiquemakowski.github.io/experdyn/reference/print.experdyn_resampled.md)
  :

  Print method for `experdyn_resampled` objects

- [`print(`*`<experdyn_rqa>`*`)`](https://dominiquemakowski.github.io/experdyn/reference/print.experdyn_rqa.md)
  :

  Print method for `experdyn_rqa` objects

- [`print(`*`<experdyn_statespace>`*`)`](https://dominiquemakowski.github.io/experdyn/reference/print.experdyn_statespace.md)
  :

  Print method for `experdyn_statespace` objects

## Internal helpers

Not exported; documented for contributors.

## Package

- [`experdyn`](https://dominiquemakowski.github.io/experdyn/reference/experdyn-package.md)
  [`experdyn-package`](https://dominiquemakowski.github.io/experdyn/reference/experdyn-package.md)
  : experdyn: Experiential Dynamics for ESM Time Series
