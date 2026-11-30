# Core RQA computation for a single embedded matrix

Core RQA computation for a single embedded matrix

## Usage

``` r
.rqa_single(x, r, min_diag, min_vert)
```

## Arguments

- x:

  Numeric matrix where each row is a state-space point.

- r:

  Euclidean distance threshold (applied to z-scored data).

- min_diag:

  Minimum diagonal line length for DET/L/ENTR.

- min_vert:

  Minimum vertical line length for LAM/TT.

## Value

Named list of RQA measures plus the sparse recurrence data frame.
