# Safe Linear Interpolation

A thin wrapper around
[`stats::approx()`](https://rdrr.io/r/stats/approxfun.html) that
gracefully handles `NA` values and series that are too short to be
interpolated. Output is clamped to the range of valid observations — no
extrapolation beyond the data.

## Usage

``` r
.safe_approx(x, y, xout, min_pts = 2)
```

## Arguments

- x:

  Numeric vector of known *x* positions.

- y:

  Numeric vector of known *y* values (possibly containing `NA`s).

- xout:

  Numeric vector of output positions.

- min_pts:

  Minimum number of non-`NA` observations required.

## Value

Numeric vector of interpolated values, the same length as `xout`.
Positions outside `[min(x_valid), max(x_valid)]` are returned as `NA`.
