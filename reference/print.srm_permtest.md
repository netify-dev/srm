# Print a permutation test result

Displays observed variance components, the mean of the null
distribution, one-tailed p-values, and significance codes.

## Usage

``` r
# S3 method for class 'srm_permtest'
print(x, ...)
```

## Arguments

- x:

  An object of class `srm_permtest`.

- ...:

  Additional arguments (ignored).

## Value

Invisibly returns `x`.

## Details

The significance stars summarize tail position only. Under
`method = "relabel"` only the relationship-covariance row is
informative, and the unique-variance row is uninformative under either
null; see
[`permute_srm()`](https://netify-dev.github.io/srm/reference/permute_srm.md).
