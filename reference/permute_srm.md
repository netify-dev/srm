# Permutation test for SRM variance components

Compares observed SRM variance and covariance components against a
permutation (randomization) null distribution that preserves network
size and the marginal distribution of tie values but destroys relational
structure.

## Usage

``` r
permute_srm(
  mat,
  n_perms = 1000,
  time = NULL,
  seed = NULL,
  method = c("entry", "relabel"),
  mode = c("auto", "unipartite", "bipartite")
)
```

## Arguments

- mat:

  A square matrix, list of square matrices, `netify` object, or an
  object of class `srm`. Two-mode networks are not supported; an error
  is raised for rectangular input or a two-mode design.

- n_perms:

  Number of permutations (default 1000).

- time:

  Optional time points to subset to.

- seed:

  Optional random seed for reproducibility.

- method:

  Permutation null. `"entry"` (default) shuffles the observed
  off-diagonal entries across the observed off-diagonal cells, a
  no-structure reference for all components. `"relabel"` permutes rows
  and columns independently; under that null only the
  relationship-covariance (reciprocity) comparison is informative. See
  Details.

- mode:

  Network design, as in
  [`srm()`](https://netify-dev.github.io/srm/reference/srm.md). An
  explicit bipartite design is refused even when its matrix is square. A
  fitted `srm` object retains its declared design.

## Value

An object of class `srm_permtest` containing:

- observed:

  Named vector of observed variance components.

- perm_dist:

  Matrix of permuted variance components (`n_perms` x components).

- p_values:

  One-tailed p-values for each component.

- n_perms:

  Number of permutations used.

- method:

  Permutation method used (`"entry"` or `"relabel"`).

## Details

With `method = "entry"`, the observed (non-missing) off-diagonal entries
of each matrix are shuffled without replacement and reassigned to the
same off-diagonal cells. The diagonal and the missingness pattern are
preserved. This destroys actor structure, partner structure, and the
pairing of \\(i,j)\\ with \\(j,i)\\, while keeping the marginal
distribution of tie values. It is a no-structure reference for actor
variance, partner variance, relationship covariance, and actor-partner
covariance.

With `method = "relabel"`, rows and columns are permuted independently.
This rearranges row and column means but leaves their multiset
essentially intact, so the null distributions of actor variance, partner
variance, and actor-partner covariance track the observed values and do
not test actor or partner heterogeneity. Only the
relationship-covariance comparison is informative, because independent
relabeling destroys the \\(i,j)\\/\\(j,i)\\ pairing.

Under either null, the structure removed from the other components moves
into the dyadic residual, so the permuted unique variance is typically
at least as large as the observed value. A p-value near 1 for unique
variance is uninformative and does not imply that dyadic effects are
absent.

For longitudinal input (a list of matrices), each time period is
permuted independently and components are averaged across periods.

The plot method
([`plot.srm_permtest()`](https://netify-dev.github.io/srm/reference/plot.srm_permtest.md))
shows each null distribution as a histogram with the observed value
marked.

## Examples

``` r
# \donttest{
data(classroom)
pt = permute_srm(classroom, n_perms = 200, seed = 6886)
print(pt)
#> SRM Permutation Test
#> Permutations: 200
#> Null: entry (off-diagonal entry shuffle)
#> -------------------------------------------------- 
#> Component                Observed Mean(Null)      p
#> -------------------------------------------------- 
#> Actor Var                  1.4000     0.0030  0.005 **
#> Partner Var                0.8539     0.0077  0.005 **
#> Unique Var                 1.0546     3.1658  1.000 
#> Relationship Cov           0.6885    -0.0765  0.055 .
#> Actor-Partner Cov         -0.2525     0.0155  0.995 
#> ---
#> Signif. codes: 0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1
# }
```
