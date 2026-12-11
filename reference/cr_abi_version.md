# Query the loaded `libcomposablerecurrences` ABI version

Ensures the shared library is loaded and returns its integer ABI
version.

## Usage

``` r
cr_abi_version()
```

## Value

Integer scalar giving the C ABI version.

## See also

Other library:
[`cr_has_lib()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_has_lib.md),
[`cr_lib_path()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_lib_path.md)

## Examples

``` r
cr_abi_version()
#> [1] 1
```
