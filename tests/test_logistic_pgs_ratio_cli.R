#!/usr/bin/env Rscript
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))
root <- dirname(dirname(script_path))
comparison_script <- file.path(root, "scripts/fpgs/compare_logistic_pgs_ratios.R")
set.seed(918)
out <- tempfile("logistic-comparison-cli-")
dir.create(out)
n <- 1600
IID <- as.character(seq_len(n))
FID <- as.character(rep(1:800, each = 2))
father1 <- rep(rnorm(800), each = 2)
mother1 <- rep(rnorm(800), each = 2)
father2 <- 0.8 * father1 + 0.6 * rep(rnorm(800), each = 2)
mother2 <- 0.8 * mother1 + 0.6 * rep(rnorm(800), each = 2)
residual1 <- rnorm(n, sd = sqrt(0.5))
residual2 <- 0.8 * residual1 + 0.6 * rnorm(n, sd = sqrt(0.5))
score1 <- (father1 + mother1) / 2 + residual1
score2 <- (father2 + mother2) / 2 + residual2
age <- rnorm(n)
sex <- rbinom(n, 1, 0.5)
agesex <- age * sex
V1 <- rnorm(n)
V2 <- rnorm(n)
y <- rbinom(n, 1, plogis(-0.4 + 0.4 * score1 + 0.4 * score2 + 0.1 * age +
    0.1 * father1 + 0.1 * father2 + rep(rnorm(800, sd = 0.5), each = 2)))
direct <- data.frame(FID, IID, proband = score1, paternal = father1, maternal = mother1)
population <- data.frame(FID, IID, proband = score2, paternal = father2, maternal = mother2)
population <- population[rev(8:n), ]
direct$maternal[c(13, 14)] <- NA
phenotype <- data.frame(FID, IID, eversmoker = y)
phenotype$eversmoker[20] <- NA
covariates <- data.frame(FID, IID, age, sex, agesex, V1, V2)
covariates$V1[30] <- NA
for (name in c("direct", "population", "phenotype", "covariates")) {
    write.table(get(name), file.path(out, paste0(name, ".txt")), row.names = FALSE, quote = FALSE)
}
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla",
    comparison_script, "--pgs-direct", file.path(out, "direct.txt"),
    "--pgs-population", file.path(out, "population.txt"), "--phenofile", file.path(out, "phenotype.txt"),
    "--covar", file.path(out, "covariates.txt"), "--outpath", file.path(out, "result")),
    stdout = file.path(out, "log.txt"), stderr = file.path(out, "log.txt"))
if (status != 0) cat(readLines(file.path(out, "log.txt")), sep = "\n")
stopifnot(status == 0)
result <- read.table(file.path(out, "result.comparison.tsv"), header = TRUE, sep = "\t")
stopifnot(result$sample_n == 1589, is.finite(result$se_difference), result$p >= 0,
          result$p <= 1, abs(result$difference - result$ratio_dge + result$ratio_population) < 1e-12)
stopifnot(abs(result$p - pnorm(result$z, lower.tail = FALSE)) < 1e-12,
          !any(grepl("^product_", names(result))))
print(result)
source(comparison_script)
population$FID[1] <- "mismatched_family"
write.table(population, file.path(out, "mismatched.txt"), row.names = FALSE, quote = FALSE)
bad <- try(prepare_comparison_data(file.path(out, "direct.txt"), file.path(out, "mismatched.txt"),
     file.path(out, "phenotype.txt"), file.path(out, "covariates.txt"), "eversmoker"), silent = TRUE)
stopifnot(inherits(bad, "try-error"), grepl("family membership", as.character(bad)))
cat("CLI exact shared-sample and mismatched-family checks passed\n")
