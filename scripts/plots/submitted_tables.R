# Readers for the submitted November 20 tables. A caller can explicitly use
# saved tables to redraw a figure, or use fresh analysis TSVs in the same schema.

submitted_codes <- function(values, project_root) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite")
  traits <- jsonlite::fromJSON(file.path(project_root, "config", "traits.json"))$phenotypes
  lookup <- setNames(traits$code, tolower(traits$name))
  aliases <- c("ea" = "ea", "bpd" = "bpd", "bps" = "bps", "hdl" = "hdl",
               "non-hdl" = "nonhdl", "drinks-per-week" = "dpw", "income" = "income")
  lookup <- c(lookup, aliases)
  codes <- unname(lookup[tolower(trimws(values))])
  if (anyNA(codes)) stop("Unknown submitted trait: ", paste(unique(values[is.na(codes)]), collapse = ", "))
  codes
}

submitted_h2 <- function(path, project_root) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl")
  tab <- as.data.frame(readxl::read_excel(path, sheet = "Supplementary Table 7", col_types = "text"))
  tab <- tab[is.finite(suppressWarnings(as.numeric(tab[[8]]))), ]
  parse_pair <- function(x) {
    match <- regexec("^\\s*([-+0-9.eE]+)\\s*\\(([-+0-9.eE]+)\\)\\s*$", x)
    pieces <- regmatches(x, match)
    if (any(lengths(pieces) != 3L)) stop("Invalid estimate (SE) in Table 7")
    do.call(rbind, lapply(pieces, function(z) as.numeric(z[2:3])))
  }
  direct <- parse_pair(tab[[2]])
  population <- parse_pair(tab[[3]])
  data.frame(phenotype = submitted_codes(tab[[1]], project_root),
             direct_h2 = direct[, 1], direct_h2_se = direct[, 2],
             pop_h2 = population[, 1], pop_h2_se = population[, 2],
             p = as.numeric(tab[[6]]), p_adj = as.numeric(tab[[8]]))
}

submitted_cross_trait <- function(path, project_root) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl")
  tab <- as.data.frame(readxl::read_excel(path, sheet = "Supplementary Table 9", skip = 1))
  tab <- tab[is.finite(suppressWarnings(as.numeric(tab[[7]]))), ]
  if (nrow(tab) != 496L) stop("Expected 496 submitted genetic-correlation tests")
  data.frame(pheno1 = submitted_codes(tab[[1]], project_root),
             pheno2 = submitted_codes(tab[[2]], project_root),
             direct_rg = as.numeric(tab[[3]]), direct_rg_se = as.numeric(tab[[4]]),
             pop_rg = as.numeric(tab[[5]]), pop_rg_se = as.numeric(tab[[6]]),
             p = as.numeric(tab[[7]]), p_adj = as.numeric(tab[[9]]),
             status = "success", included_in_p_adjustment = TRUE)
}
