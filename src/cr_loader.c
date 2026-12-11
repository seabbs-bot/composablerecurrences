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

static void *cr_sym(cr_dl_t h, const char *name) {
#ifdef _WIN32
  void *p = (void *)GetProcAddress(h, name);
#else
  void *p = dlsym(h, name);
#endif
  if (p == NULL) {
    Rf_error("libcomposablerecurrences is missing symbol '%s'", name);
  }
  return p;
}

#define CR_LOAD_SYM(dst, h, name)        \
  do {                                   \
    void *p_ = cr_sym((h), (name));      \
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
  if (last_sep > 0) {
    wchar_t *wdir = (wchar_t *)R_alloc((size_t)(last_sep + 1), sizeof(wchar_t));
    memcpy(wdir, wpath, (size_t)last_sep * sizeof(wchar_t));
    wdir[last_sep] = L'\0';
    AddDllDirectory(wdir);
    DWORD plen = GetEnvironmentVariableW(L"PATH", NULL, 0);
    size_t add_len = (size_t)last_sep;
    size_t total = (size_t)plen + add_len + 2;
    wchar_t *new_path = (wchar_t *)R_alloc(total, sizeof(wchar_t));
    if (plen > 0) {
      DWORD got = GetEnvironmentVariableW(L"PATH", new_path, plen);
      if (got > 0 && wcsstr(new_path, wdir) == NULL) {
        new_path[got] = L';';
        memcpy(new_path + got + 1, wdir, (add_len + 1) * sizeof(wchar_t));
        SetEnvironmentVariableW(L"PATH", new_path);
      }
    } else {
      SetEnvironmentVariableW(L"PATH", wdir);
    }
  }
  cr_dl_t h = LoadLibraryExW(
      wpath, NULL,
      LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR | LOAD_LIBRARY_SEARCH_DEFAULT_DIRS |
          LOAD_LIBRARY_SEARCH_USER_DIRS
  );
  if (h == NULL) {
    DWORD code = GetLastError();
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
  CR_LOAD_SYM(tbl.abi_version, h, "cr_abi_version");
  int32_t abi = tbl.abi_version();
  if (abi != CR_ABI_VERSION) {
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
