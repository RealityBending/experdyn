# experdyn: Experiential Dynamics for ESM Time Series

**experdyn** provides a growing toolkit for applying nonlinear dynamics
and complexity science to behavioral time series from Experience
Sampling Method (ESM) / Ecological Momentary Assessment (EMA) studies.

### What is an ESM study?

Participants receive repeated notifications throughout the day (e.g.,
every 1-3 hours) and respond to short questionnaires about their current
mood, activity, or psychological state. The resulting data are
inherently **irregularly sampled** multivariate time series — one series
per participant.

### What does experdyn offer?

The package is organised around three main themes:

- Preprocessing:

  Regularise and clean raw ESM time series before analysis, and reduce
  questionnaire items to within-person factor scores. Key functions:
  [`resample_timeseries()`](https://dominiquemakowski.github.io/experdyn/reference/resample_timeseries.md),
  [`fa_multilevel()`](https://dominiquemakowski.github.io/experdyn/reference/fa_multilevel.md).

- State-space methods:

  Reconstruct the attractor of a dynamical system via delay-based
  embedding (Takens' theorem).

- Complexity measures:

  Compute entropy, fractal dimensions, recurrence quantification
  analysis, and related indices that capture the nonlinear temporal
  structure of psychological dynamics.

## See also

Useful links:

- <https://github.com/RealityBending/experdyn>

- <https://dominiquemakowski.github.io/experdyn/>

- Report bugs at <https://github.com/RealityBending/experdyn/issues>

## Author

**Maintainer**: Dominique Makowski <D.Makowski@sussex.ac.uk>
([ORCID](https://orcid.org/0000-0001-5375-9967))
