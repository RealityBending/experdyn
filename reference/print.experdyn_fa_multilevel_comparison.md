# Print an experdyn_fa_multilevel_comparison object

Print an experdyn_fa_multilevel_comparison object

## Usage

``` r
# S3 method for class 'experdyn_fa_multilevel_comparison'
print(x, digits = 2L, ...)
```

## Arguments

- x:

  An `experdyn_fa_multilevel_comparison` object, returned by
  [`fa_multilevel()`](https://realitybendinglab.com/experdyn/reference/fa_multilevel.md)
  when several values of `nfactors` are given.

- digits:

  `[integer(1): 2]`\
  Number of decimal places for `BIC_weight` and `Explained`
  (log-likelihood and information criteria are shown with 1 decimal).

- ...:

  Ignored.

## Value

`x`, invisibly.
