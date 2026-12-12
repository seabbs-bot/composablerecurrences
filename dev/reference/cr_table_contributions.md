# Right-truncate an observed reporting triangle by report time

Zeroes cells of an observed reporting triangle (`lags x primary_times`
or `strata x lags x primary_times`, lag 0 first) whose report time
exceeds `stop` (`s + l > stop`). The cut and output dimensions match
`cr_contributions(..., indexing = "primary", start = start, stop = stop)`.

## Usage

``` r
cr_table_contributions(table, start = 1L, stop = NULL)
```

## Arguments

- table:

  Numeric matrix (`L x T_in`) or 3D array (`S x L x T_in`) of observed
  counts indexed by primary onset time, with lag 0 in row 1.

- start:

  Integer 1-based first primary time to keep (`1L` by default).

- stop:

  Integer 1-based last observed report time (`T_in` by default).

## Value

Matrix (`L x N_cols`) or 3D array (`S x L x N_cols`) matching the rank
of `table`.

## See also

Other convolution:
[`cr_compose_delays()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_compose_delays.md),
[`cr_contributions()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_contributions.md),
[`cr_convolve()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_convolve.md),
[`cr_kernel()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_kernel.md)

## Examples

``` r
tri <- matrix(1:12, nrow = 3, ncol = 4)
cr_table_contributions(tri, stop = 4L)
#>      [,1] [,2] [,3] [,4]
#> [1,]    1    4    7   10
#> [2,]    2    5    8    0
#> [3,]    3    6    0    0
```
