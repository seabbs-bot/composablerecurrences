# Stage prebuilt libcomposablerecurrences into the installed package directory
# during R CMD INSTALL so users need no post-install step.

args <- commandArgs(trailingOnly = TRUE)
pkg_root <- if (length(args) >= 1L && nzchar(args[[1L]])) args[[1L]] else "."

detect_target <- function() {
  sys <- tolower(Sys.info()[["sysname"]])
  arch <- tolower(Sys.info()[["machine"]])
  is_arm <- arch %in% c("arm64", "aarch64")
  is_x64 <- arch %in% c("x86_64", "x86-64", "amd64")
  if (sys == "darwin" && is_arm) {
    return("macos-aarch64")
  }
  if (sys == "linux" && is_x64) {
    return("linux-x86_64")
  }
  if (sys == "linux" && is_arm) {
    return("linux-aarch64")
  }
  if (sys == "windows" && is_x64) {
    return("windows-x86_64")
  }
  return(NULL)
}

lib_rel_candidates <- function(target) {
  if (identical(target, "windows-x86_64") || .Platform$OS.type == "windows") {
    return(c(
      file.path("bin", "libcomposablerecurrences.dll"),
      file.path("lib", "libcomposablerecurrences.dll")
    ))
  }
  if (identical(target, "macos-aarch64") ||
      tolower(Sys.info()[["sysname"]]) == "darwin") {
    return(file.path("lib", "libcomposablerecurrences.dylib"))
  }
  return(file.path("lib", "libcomposablerecurrences.so"))
}

has_staged_lib <- function(root, rels) {
  any(file.exists(file.path(root, rels)))
}

copy_tree <- function(src, dst) {
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src, all.files = FALSE, full.names = TRUE)
  for (e in entries) {
    file.copy(e, dst, recursive = TRUE, overwrite = TRUE)
  }
}

r_pkg_dir <- Sys.getenv("R_PACKAGE_DIR", unset = "")
staged_src <- file.path(pkg_root, "inst", "crlib")
dest_root <- if (nzchar(r_pkg_dir)) {
  file.path(r_pkg_dir, "crlib")
} else {
  staged_src
}

target <- detect_target()
rels <- lib_rel_candidates(target)
primary_rel <- rels[[1L]]

# 1. Already staged in destination or in package source tree
if (has_staged_lib(dest_root, rels)) {
  message("composablerecurrences: using staged runtime in ", dest_root)
  quit(save = "no", status = 0L)
}
if (!identical(dest_root, staged_src) && has_staged_lib(staged_src, rels)) {
  message("composablerecurrences: copying staged runtime from ", staged_src)
  copy_tree(staged_src, dest_root)
  quit(save = "no", status = 0L)
}

# 2. Local bundle directory or explicit shared library path via env var
bundle_env <- Sys.getenv("COMPOSABLERECURRENCES_BUNDLE", unset = "")
lib_env <- Sys.getenv("COMPOSABLERECURRENCES_LIB", unset = "")

if (nzchar(bundle_env) && dir.exists(bundle_env)) {
  message("composablerecurrences: staging bundle from ", bundle_env)
  copy_tree(bundle_env, dest_root)
  if (has_staged_lib(dest_root, rels)) {
    quit(save = "no", status = 0L)
  }
}

if (nzchar(lib_env) && file.exists(lib_env)) {
  norm_lib <- normalizePath(lib_env, mustWork = TRUE)
  lib_parent <- dirname(norm_lib)
  parent_bundle <- dirname(lib_parent)
  if (basename(lib_parent) %in% c("lib", "bin") &&
      dir.exists(file.path(parent_bundle, "share", "julia"))) {
    message("composablerecurrences: staging bundle surrounding ", norm_lib)
    copy_tree(parent_bundle, dest_root)
  } else {
    sub_dir <- file.path(dest_root, dirname(primary_rel))
    dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(norm_lib, file.path(dest_root, primary_rel), overwrite = TRUE)
  }
  quit(save = "no", status = 0L)
}

# 3. Download prebuilt platform bundle at R CMD INSTALL time unless disabled
if (identical(tolower(Sys.getenv("COMPOSABLERECURRENCES_OFFLINE")), "true")) {
  message("composablerecurrences: offline install; skipping binary download")
  quit(save = "no", status = 0L)
}

if (!is.null(target)) {
  ext <- if (target == "windows-x86_64") "zip" else "tar.gz"
  asset <- sprintf("libcomposablerecurrences-%s.%s", target, ext)
  tag <- Sys.getenv("COMPOSABLERECURRENCES_CLIB_TAG", unset = "clib-v0.1.0")
  custom_base <- Sys.getenv("COMPOSABLERECURRENCES_RELEASE_BASE", unset = "")
  bases <- c(
    if (nzchar(custom_base)) custom_base,
    sprintf(
      "https://github.com/seabbs-bot/composablerecurrences/releases/download/%s",
      tag
    ),
    "https://github.com/EpiAware/ComposableRecurrences.jl/releases/latest/download"
  )
  tmp_archive <- tempfile(fileext = paste0(".", ext))
  tmp_unpack <- tempfile("crlib_unpack_")
  dir.create(tmp_unpack, recursive = TRUE, showWarnings = FALSE)
  old_timeout <- getOption("timeout")
  options(timeout = max(300L, old_timeout))
  on.exit({
    options(timeout = old_timeout)
    unlink(c(tmp_archive, tmp_unpack), recursive = TRUE)
  }, add = TRUE)

  for (b in bases) {
    url <- paste0(sub("/+$", "", b), "/", asset)
    ok <- tryCatch({
      suppressWarnings(
        utils::download.file(url, tmp_archive, mode = "wb", quiet = TRUE)
      ) == 0L && file.exists(tmp_archive) && file.info(tmp_archive)$size > 1024
    }, error = function(e) FALSE)
    if (isTRUE(ok)) {
      message("composablerecurrences: downloaded ", url)
      extracted <- tryCatch({
        if (ext == "zip") {
          utils::unzip(tmp_archive, exdir = tmp_unpack)
        } else {
          utils::untar(tmp_archive, exdir = tmp_unpack)
        }
        TRUE
      }, error = function(e) FALSE)
      if (isTRUE(extracted)) {
        cand_dir <- file.path(
          tmp_unpack, sprintf("libcomposablerecurrences-%s", target)
        )
        src_dir <- if (dir.exists(cand_dir)) cand_dir else tmp_unpack
        copy_tree(src_dir, dest_root)
        if (has_staged_lib(dest_root, rels)) {
          message("composablerecurrences: staged prebuilt C library")
          quit(save = "no", status = 0L)
        }
      }
    }
  }
  message(
    "composablerecurrences: prebuilt archive not yet available for ",
    target,
    "; building C shim without bundled runtime"
  )
}

quit(save = "no", status = 0L)
