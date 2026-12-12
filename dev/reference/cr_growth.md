# Solve the Euler-Lotka growth rate, stratum profile, and exponential seed

Computes the asymptotic exponential growth rate `rate`, the normalised
stationary stratum profile (`sum(profile) == 1`), and an optional
pre-observation exponential seed history of length `n_history` for a
linear or coupled multi-strata renewal equation.

## Usage

``` r
cr_growth(gi, r0 = 1, coupling = NULL, initial_infections = 1, n_history = 0L)
```

## Arguments

- gi:

  Numeric vector of generation-interval weights (lag 1 first).

- r0:

  Reproduction number or stratum gain: scalar or numeric vector of
  length `n_strata`.

- coupling:

  Optional `S x S` numeric contact or mixing matrix (`NULL` for
  independent strata).

- initial_infections:

  Total infections at time 0 across all strata, apportioned across
  strata by `profile` when building `history`.

- n_history:

  Integer number of pre-start history steps (`0L` to omit `history`).

## Value

Named list with `rate` (numeric scalar when `coupling` is supplied or
`S == 1`, or numeric vector of length `S` when `coupling = NULL` and
`length(r0) > 1`), `profile` (numeric vector of length `S` when
`coupling` is supplied, `1` when `S == 1`, or `NULL` for uncoupled
multi-strata), and `history` (`NULL`, length-`n_history` vector when
`S == 1` and `coupling = NULL`, or `S x n_history` matrix).

## See also

Other utilities:
[`cr_window_sums()`](https://seabbs.github.io/composablerecurrences/dev/reference/cr_window_sums.md)

## Examples

``` r
cr_growth(c(0.2, 0.5, 0.3), r0 = 1.4, n_history = 3L)
#> $rate
#> [1] 0.1633513
#> 
#> $profile
#> [1] 1
#> 
#> $history
#> [1] 0.7212983 0.8492928 1.0000000
#> 
```
