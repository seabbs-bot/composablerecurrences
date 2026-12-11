# Locate the bundled or configured `libcomposablerecurrences` shared library

Searches for the shared library staged inside the installed package
during installation, falling back to
`getOption("composablerecurrences.lib_path")` and
`Sys.getenv("COMPOSABLERECURRENCES_LIB")`.

## Usage

``` r
cr_lib_path()
```

## Value

Character scalar giving the resolved path, or `""` when absent.

## See also

Other library:
[`cr_abi_version()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_abi_version.md),
[`cr_has_lib()`](https://seabbs-bot.github.io/composablerecurrences/reference/cr_has_lib.md)

## Examples

``` r
cr_lib_path()
#> [1] "/home/runner/work/_temp/Library/composablerecurrences/crlib/lib/libcomposablerecurrences.so"
```
