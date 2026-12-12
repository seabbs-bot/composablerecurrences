#include "cr_loader.h"
#include <string.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
typedef HMODULE cr_dl_t;
#else
#include <dlfcn.h>
typedef void *cr_dl_t;
#endif

static cr_dl_t g_handle = NULL;
static cr_api_table_t g_api = {0};

#ifdef _WIN32
static void cr_win_preload_dir(const wchar_t *wdir, int dir_len) {
  static const wchar_t *const dlls[] = {
      L"libwinpthread-1.dll",
      L"libgcc_s_seh-1.dll",
      L"libquadmath-0.dll",
      L"libgfortran-5.dll",
      L"libstdc++-6.dll",
      L"libopenlibm.dll",
      L"libpcre2-8.dll",
      L"libopenblas64_.dll",
      NULL
  };
  wchar_t *buf = (wchar_t *)R_alloc((size_t)dir_len + 64, sizeof(wchar_t));
  memcpy(buf, wdir, (size_t)dir_len * sizeof(wchar_t));
  buf[dir_len] = L'\\';
  for (int i = 0; dlls[i] != NULL; ++i) {
    size_t n = wcslen(dlls[i]);
    if (n < 60) {
      memcpy(buf + dir_len + 1, dlls[i], (n + 1) * sizeof(wchar_t));
      (void)LoadLibraryExW(buf, NULL, LOAD_WITH_ALTERED_SEARCH_PATH);
    }
  }
}

static void cr_win_restore_path(
    int env_saved, const wchar_t *old_path, int had_path
) {
  if (!env_saved) {
    return;
  }
  SetDllDirectoryW(NULL);
  SetEnvironmentVariableW(L"PATH", had_path ? old_path : NULL);
}

static void cr_close_lib(cr_dl_t h) {
  FreeLibrary(h);
}
#else
static void cr_close_lib(cr_dl_t h) {
  dlclose(h);
}
#endif

static void *cr_sym_ptr(cr_dl_t h, const char *name) {
  void *p = NULL;
#ifdef _WIN32
  FARPROC fp = GetProcAddress(h, name);
  if (fp != NULL) {
    memcpy(&p, &fp, sizeof(p));
  }
#else
  p = dlsym(h, name);
#endif
  if (p == NULL) {
    cr_close_lib(h);
    Rf_error("libcomposablerecurrences is missing symbol '%s'", name);
  }
  return p;
}

#define CR_LOAD_SYM(dst, h, name)        \
  do {                                   \
    void *p_ = cr_sym_ptr((h), (name));  \
    memcpy(&(dst), &p_, sizeof((dst)));  \
  } while (0)

SEXP c_cr_load_lib(SEXP s_path) {
  if (g_api.loaded) {
    return Rf_ScalarLogical(1);
  }
  if (TYPEOF(s_path) != STRSXP || Rf_length(s_path) != 1) {
    Rf_error("'path' must be a single character string");
  }
  const char *path = Rf_translateCharUTF8(STRING_ELT(s_path, 0));

#ifdef _WIN32
  int wlen = MultiByteToWideChar(CP_UTF8, 0, path, -1, NULL, 0);
  if (wlen <= 0) {
    Rf_error("Failed to convert library path '%s' to UTF-16", path);
  }
  wchar_t *wpath = (wchar_t *)R_alloc((size_t)wlen, sizeof(wchar_t));
  MultiByteToWideChar(CP_UTF8, 0, path, -1, wpath, wlen);
  int last_sep = -1;
  for (int i = 0; i < wlen; ++i) {
    if (wpath[i] == L'/') {
      wpath[i] = L'\\';
    }
    if (wpath[i] == L'\\') {
      last_sep = i;
    }
  }
  wchar_t *old_path = NULL;
  int had_path = 0;
  int env_saved = 0;
  if (last_sep > 0) {
    wchar_t *wdir = (wchar_t *)R_alloc((size_t)(last_sep + 1), sizeof(wchar_t));
    memcpy(wdir, wpath, (size_t)last_sep * sizeof(wchar_t));
    wdir[last_sep] = L'\0';
    SetDllDirectoryW(wdir);
    env_saved = 1;
    DWORD plen = GetEnvironmentVariableW(L"PATH", NULL, 0);
    if (plen > 0) {
      old_path = (wchar_t *)R_alloc((size_t)plen, sizeof(wchar_t));
      DWORD got = GetEnvironmentVariableW(L"PATH", old_path, plen);
      if (got > 0 && got < plen) {
        had_path = 1;
        size_t add_len = (size_t)last_sep;
        wchar_t *new_path = (wchar_t *)R_alloc(
            add_len + 1 + (size_t)got + 1, sizeof(wchar_t)
        );
        memcpy(new_path, wdir, add_len * sizeof(wchar_t));
        new_path[add_len] = L';';
        memcpy(
            new_path + add_len + 1, old_path, ((size_t)got + 1) * sizeof(wchar_t)
        );
        SetEnvironmentVariableW(L"PATH", new_path);
      }
    } else {
      SetEnvironmentVariableW(L"PATH", wdir);
    }
    cr_win_preload_dir(wdir, last_sep);
  }
  cr_dl_t h = LoadLibraryExW(wpath, NULL, LOAD_WITH_ALTERED_SEARCH_PATH);
  if (h == NULL) {
    DWORD code = GetLastError();
    cr_win_restore_path(env_saved, old_path, had_path);
    Rf_error(
        "Failed to load '%s' (Windows error %lu)", path, (unsigned long)code
    );
  }
#else
  cr_dl_t h = dlopen(path, RTLD_NOW | RTLD_LOCAL);
  if (h == NULL) {
    const char *err = dlerror();
    Rf_error(
        "Failed to load '%s': %s", path, err ? err : "unknown dlopen error"
    );
  }
#endif

  cr_api_table_t tbl;
  memset(&tbl, 0, sizeof(tbl));
#ifdef _WIN32
  FARPROC fp_abi = GetProcAddress(h, "cr_abi_version");
  if (fp_abi == NULL) {
    cr_win_restore_path(env_saved, old_path, had_path);
    cr_close_lib(h);
    Rf_error("libcomposablerecurrences is missing symbol 'cr_abi_version'");
  }
  memcpy(&tbl.abi_version, &fp_abi, sizeof(tbl.abi_version));
  int32_t abi = tbl.abi_version();
  cr_win_restore_path(env_saved, old_path, had_path);
#else
  CR_LOAD_SYM(tbl.abi_version, h, "cr_abi_version");
  int32_t abi = tbl.abi_version();
#endif
  if (abi != CR_ABI_VERSION) {
    cr_close_lib(h);
    Rf_error(
        "ABI mismatch for '%s': expected %d, got %d",
        path, (int)CR_ABI_VERSION, (int)abi
    );
  }
  CR_LOAD_SYM(tbl.recurrence_sizes, h, "cr_recurrence_sizes");
  CR_LOAD_SYM(tbl.recurrence_run, h, "cr_recurrence_run");
  CR_LOAD_SYM(tbl.step_particles, h, "cr_recurrence_step_particles");
  CR_LOAD_SYM(tbl.recurrence_simple, h, "cr_recurrence_simple");
  CR_LOAD_SYM(tbl.recurrence_depletion, h, "cr_recurrence_depletion");
  CR_LOAD_SYM(tbl.convolve, h, "cr_convolve");
  CR_LOAD_SYM(tbl.contributions, h, "cr_contributions");
  CR_LOAD_SYM(tbl.table_contributions, h, "cr_table_contributions");
  CR_LOAD_SYM(tbl.window_sums, h, "cr_window_sums");
  CR_LOAD_SYM(tbl.growth, h, "cr_growth");
  CR_LOAD_SYM(tbl.compose_delays, h, "cr_compose_delays");
  CR_LOAD_SYM(tbl.smc_run, h, "cr_smc_run");
  CR_LOAD_SYM(tbl.smc2_run, h, "cr_smc2_run");
  tbl.loaded = 1;

  g_handle = h;
  g_api = tbl;
  return Rf_ScalarLogical(1);
}

SEXP c_cr_is_loaded(void) {
  return Rf_ScalarLogical(g_api.loaded ? 1 : 0);
}

const cr_api_table_t *cr_require_api(void) {
  if (!g_api.loaded) {
    Rf_error("libcomposablerecurrences is not loaded");
  }
  return &g_api;
}

SEXP c_cr_abi_version(void) {
  const cr_api_table_t *api = cr_require_api();
  return Rf_ScalarInteger((int)api->abi_version());
}

void cr_check_status(int32_t status, const char *where) {
  if (status == CR_OK) {
    return;
  }
  const char *reason = "unknown status";
  switch (status) {
    case CR_ERR_NULL_PTR:
      reason = "unexpected null pointer (CR_ERR_NULL_PTR)";
      break;
    case CR_ERR_INVALID_DIM:
      reason = "invalid dimension or time range (CR_ERR_INVALID_DIM)";
      break;
    case CR_ERR_INVALID_ARG:
      reason = "invalid argument or option value (CR_ERR_INVALID_ARG)";
      break;
    case CR_ERR_RUNTIME:
      reason = "runtime evaluation failure (CR_ERR_RUNTIME)";
      break;
    default:
      break;
  }
  Rf_error("%s failed: %s (code %d)", where, reason, (int)status);
}
