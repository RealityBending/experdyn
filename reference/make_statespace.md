# Build Multivariate State-Space Embedding

Constructs a delayed-coordinate multivariate state-space embedding for
each participant subseries.

The function is compatible with objects returned by
[`resample_timeseries()`](https://dominiquemakowski.github.io/experdyn/reference/resample_timeseries.md).
When multiple participants/subseries are present, each subseries is
embedded independently and then combined.

## Usage

``` r
make_statespace(data, delay = 1, dimensions = 2)
```

## Arguments

- data:

  A data frame, or an object returned by
  [`resample_timeseries()`](https://dominiquemakowski.github.io/experdyn/reference/resample_timeseries.md).

- delay:

  `[integer(1): 1]`\
  Delay (in rows) between lagged coordinates.

- dimensions:

  `[integer(1): 2]`\
  Number of delayed coordinates per variable. Variable columns are
  detected automatically as all columns except common metadata
  identifiers (`ID`, `Series_ID`, `time`, and internal helper columns).
  Non-numeric detected variable columns trigger an error.

## Value

An object of class `experdyn_statespace` — a named list with:

|  |  |
|----|----|
| Element | Description |
| `embedded` | Embedded data frame with lagged variables and series identifiers. |
| `delay` | Delay used for embedding. |
| `dimensions` | Number of embedding dimensions used. |
| `variables` | Names of embedded variables. |
| `n_series_input` | Number of participant subseries processed. |
| `n_series_embedded` | Number of subseries with sufficient points to embed. |
