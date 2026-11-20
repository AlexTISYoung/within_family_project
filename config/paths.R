# Source this helper from the repository root or use WF_PROJECT_ROOT.
wf_root <- Sys.getenv("WF_PROJECT_ROOT", unset = "")
if (!nzchar(wf_root)) {
  wf_root <- normalizePath(".", mustWork = TRUE)
  if (!file.exists(file.path(wf_root, "config", "paths.R"))) {
    stop("Run from the repository root or set WF_PROJECT_ROOT")
  }
}
wf_defaults <- c(
  WF_PROJECT_ROOT = wf_root,
  WF_DATA_ROOT = file.path(wf_root, "data"),
  WF_REFERENCE_ROOT = file.path(Sys.getenv("WF_DATA_ROOT", file.path(wf_root, "data")), "references"),
  WF_TOOLS_ROOT = file.path(wf_root, "external"),
  WF_RESULTS_ROOT = file.path(wf_root, "processed"),
  WF_MANUSCRIPT_DIR = file.path(wf_root, "manuscript")
)
for (wf_name in names(wf_defaults)) {
  if (!nzchar(Sys.getenv(wf_name))) do.call(Sys.setenv, setNames(list(wf_defaults[[wf_name]]), wf_name))
}
wf_path <- function(value) {
  expand_one <- function(text) {
    for (iteration in seq_len(50L)) {
      pattern <- "\\$\\{([A-Za-z_][A-Za-z0-9_]*)\\}"
      match <- regexpr(pattern, text, perl = TRUE)
      if (match[[1L]] < 0L) return(path.expand(text))
      token <- regmatches(text, match)
      name <- sub(pattern, "\\1", token, perl = TRUE)
      replacement <- Sys.getenv(name, unset = "")
      if (!nzchar(replacement)) stop("Set environment variable ", name, " before using this path")
      regmatches(text, match) <- replacement
    }
    stop("Cyclic or excessively nested path variables")
  }
  vapply(value, expand_one, character(1), USE.NAMES = FALSE)
}
rm(wf_name, wf_defaults, wf_root)
