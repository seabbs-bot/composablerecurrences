# Check whether the `libcomposablerecurrences` runtime is available

Attempts to load `libcomposablerecurrences` if present and verifies the
compiled ABI version against the R package shim.

## Usage

``` r
cr_has_lib()
```

## Value

Logical scalar (`TRUE` if loaded and ready, `FALSE` otherwise).

## See also

Other library:
[`cr_abi_version()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_abi_version.md),
[`cr_lib_path()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_lib_path.md)

## Examples

``` r
cr_has_lib()
#> [1] TRUE
```
