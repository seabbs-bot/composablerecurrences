# Sum a time series over consecutive or custom reporting windows

Aggregates a 1D time series or `S x T` multi-strata matrix across
inclusive 1-based window intervals.

## Usage

``` r
cr_window_sums(x, ends, starts = NULL)
```

## Arguments

- x:

  Numeric vector (`T`) or matrix (`S x T`).

- ends:

  Integer vector of 1-based inclusive window end times. When
  `starts = NULL`, windows partition consecutive intervals `1..ends[1]`,
  `(ends[1] + 1)..ends[2]`, and so on.

- starts:

  Optional integer vector of 1-based inclusive window start times
  matching `length(ends)` (allowing gaps or overlapping windows).

## Value

Numeric vector (if `x` is a vector) or `S x length(ends)` matrix.

## See also

Other utilities:
[`cr_growth()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_growth.md)

## Examples

``` r
cr_window_sums(1:14, ends = c(7L, 14L))
#> [1] 28 77
```
