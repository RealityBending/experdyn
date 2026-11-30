# Safe Natural Cubic Spline Interpolation

A thin wrapper around
[`stats::spline()`](https://rdrr.io/r/stats/splinefun.html) that
gracefully handles `NA` values and series that are too short to be
interpolated. Output is clamped to the range of valid observations — no
extrapolation beyond the data.

## Usage

``` r
.safe_spline(x, y, xout, method = "natural", min_pts = 4)
```

## Arguments

- x:

  Numeric vector of known *x* positions (e.g., time in seconds).

- y:

  Numeric vector of known *y* values (possibly containing `NA`s).

- xout:

  Numeric vector of output positions at which to evaluate the spline.

- method:

  Character string passed to
  [`stats::spline()`](https://rdrr.io/r/stats/splinefun.html). Default
  `"natural"`.

- min_pts:

  Minimum number of non-`NA` observations required; if fewer are
  available, a vector of `NA_real_` of length `length(xout)` is
  returned.

## Value

Numeric vector of interpolated values, the same length as `xout`.
Positions outside `[min(x_valid), max(x_valid)]` are returned as `NA`.
