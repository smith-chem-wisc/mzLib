# Reference values for the STAT1 runner's means when a protein was never measured in a batch (STAT1 M5b ruling 18;
# DifferentialAnalysisReferenceTests): a small label-free dataset with batches, generated here with a fixed seed, and R's
# answer for every row the runner should fit.
#
#   Rscript make_runner_batch_fixtures.R
# R is never a build, runtime or test dependency: the C# tests read the committed TSVs only.
#
# Data: one stratum, groups A (reference) and B, batches b1 (reference), b2, b3, two samples per group in each batch (12
# samples, so every batch holds the same number and emmeans's equal weights over batches are the stratum's proportions).
# log2 values = 20 + peptide offset + group effect + batch effect + a per-sample effect of the protein + noise, about 5% of
# values missing. Proteins:
#   B01-B08  3-4 peptides, every batch
#   B09      never measured in b3          B10  never measured in b1 (the reference batch)
#   B11      measured in b2 only           B12  measured in b3 only in group B (b3 is still a batch it was measured in)
#
# What R does for each protein, as the runner should (rulings 1, 3, 6, 18; GR-36): its usable peptides (valued in at least 2 samples) become one
# value per sample; lm(value ~ group + batch), with the batches it has (batch left out when it has one); moderation over the proteins with
# squeezeVar(legacy = TRUE), the prior variance following the count; means by emmeans, equal weight over the batches the protein has.
suppressPackageStartupMessages({ library(limma); library(emmeans) })
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- if (length(script) == 1) dirname(normalizePath(script)) else getwd()
fmt <- function(v) ifelse(is.na(v), "NaN", sprintf("%.17g", v))
# One protein as mzLib's ProteinSummary summarizes it (MSstats's method): x has peptide, sample and y. Where no chain of shared peptides links the
# samples, each linked part is polished alone and is a level of its own. count: the mean number of peptide values behind a sample's value.
summarize <- function(x) {
  m <- tapply(x$y, list(x$peptide, x$sample), mean); part <- seq_len(ncol(m))
  repeat { old <- part; for (r in seq_len(nrow(m))) { k <- which(!is.na(m[r, ])); part[part %in% part[k]] <- min(part[k]) }; if (all(old == part)) break }
  y <- numeric(ncol(m))
  for (l in unique(part)) {
    z <- m[, part == l, drop = FALSE]; z <- z[rowSums(!is.na(z)) > 0, , drop = FALSE]
    f <- suppressWarnings(medpolish(z, eps = 0.01, maxiter = 10, trace.iter = FALSE, na.rm = TRUE)); y[part == l] <- f$overall + f$col
  }
  data.frame(sample = colnames(m), y = y, part = factor(part), count = log2(sum(!is.na(m)) / ncol(m)))
}
set.seed(20261111)

batches <- c("b1", "b2", "b3")
samples <- expand.grid(rep = 1:2, group = c("A", "B"), batch = batches, stringsAsFactors = FALSE)
samples$sample <- sprintf("%s_%s%d", samples$batch, samples$group, samples$rep)
batchEffect <- c(b1 = 0, b2 = 0.4, b3 = -0.6)
values <- NULL
protein <- function(name, npep, effect, keep = function(s) TRUE, drop = 0.05) {
  sdSample <- 0.15 * exp(rnorm(1, 0, 0.4)); sdNoise <- 0.1 * exp(rnorm(1, 0, 0.4))
  u <- setNames(rnorm(nrow(samples), 0, sdSample), samples$sample)
  for (k in seq_len(npep)) {
    off <- rnorm(1, 0, 1)
    for (i in seq_len(nrow(samples))) {
      s <- samples[i, ]
      if (!keep(s) || runif(1) < drop) next
      y <- 20 + off + (if (s$group == "B") effect else 0) + batchEffect[[s$batch]] + u[[s$sample]] + rnorm(1, 0, sdNoise)
      values <<- rbind(values, data.frame(sample = s$sample, group = s$group, batch = s$batch,
                                          peptide = sprintf("%s_PEP%d", name, k), groups = name, y = y))
    }
  }
}
for (p in sprintf("B%02d", 1:8)) protein(p, sample(3:4, 1), rnorm(1, 0, 0.8))
protein("B09", 3, 1, keep = function(s) s$batch != "b3")
protein("B10", 3, -0.7, keep = function(s) s$batch != "b1")
protein("B11", 3, 0.5, keep = function(s) s$batch == "b2", drop = 0)
protein("B12", 3, 0.9, keep = function(s) s$batch != "b3" || s$group == "B")

fits <- list()
for (p in sprintf("B%02d", 1:12)) {
  x <- values[values$groups == p, ]
  usable <- unique(x$peptide)[sapply(unique(x$peptide), function(pp) length(unique(x$sample[x$peptide == pp])) >= 2)]
  x <- x[x$peptide %in% usable, ]
  z <- summarize(x); k <- match(z$sample, x$sample); z$group <- factor(x$group[k], levels = c("A", "B")); present <- batches[batches %in% x$batch]; z$batch <- factor(x$batch[k], levels = present)
  stopifnot(nlevels(z$part) == 1)
  m <- if (length(present) > 1) lm(y ~ group + batch, data = z) else lm(y ~ group, data = z); em <- summary(emmeans(m, ~ group))
  fits[[p]] <- list(s2 = sigma(m)^2, df = df.residual(m), count = z$count[1], est = coef(m)[["groupB"]], se = sqrt(vcov(m)["groupB", "groupB"]),
                    mean_num = em$emmean[em$group == "B"], mean_den = em$emmean[em$group == "A"], seen = paste(present, collapse = ","))
}
of <- function(k) sapply(fits, `[[`, k)
sq <- squeezeVar(of("s2"), of("df"), covariate = of("count"), legacy = TRUE); se <- sqrt(of("se")^2 / of("s2") * sq$var.post); df <- pmin(of("df") + sq$df.prior, sum(of("df")))
rows <- data.frame(protein = names(fits), contrast = "c1", batches_seen = of("seen"), log2 = of("est"), se, df, p = 2 * pt(-abs(of("est") / se), df), mean_num = of("mean_num"), mean_den = of("mean_den"))
rows <- rows[order(rows$protein), ]
for (col in c("log2", "se", "df", "p", "mean_num", "mean_den")) rows[[col]] <- fmt(rows[[col]])
values$y <- fmt(values$y)
write.table(values[, c("sample", "group", "batch", "peptide", "groups", "y")], file.path(here, "runner_batch_values.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rows, file.path(here, "runner_batch_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(
  paste("generated_utc", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste("R", R.version.string),
  paste("limma", as.character(packageVersion("limma")), "emmeans", as.character(packageVersion("emmeans"))),
  "script make_runner_batch_fixtures.R (seed 20261111)", paste("rows", nrow(rows), "fitted")
), file.path(here, "PROVENANCE_runner_batch.txt"))
cat("written", nrow(rows), "rows\n")
