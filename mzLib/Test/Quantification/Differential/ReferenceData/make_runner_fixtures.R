# Reference values for the STAT1 runner end to end (DifferentialAnalysisReferenceTests): a small label-free dataset with
# known structure, generated here with a fixed seed, and R's answer for every row the runner should fit.
#
#   Rscript make_runner_fixtures.R
# R is never a build, runtime or test dependency: the C# tests read the committed TSVs only.
#
# Data: two strata (tissue brain, liver), groups A (reference), B, C with 4 samples each; log2 values = 20 + peptide offset
# + group effect + a per-sample effect of the protein + noise, their sds drawn per protein around 0.15 and 0.1 (log-normal,
# sd 0.4, so the variances differ as real proteins' do and the prior's df is finite), about 8% of values missing. Proteins:
#   P01-P30  3-5 peptides; P01 and P02 also share one peptide, which is unique to neither and so never used
#   P31      no value in group C              P32  no value in the reference group A
#   P33      one peptide seen in group B only P34  two peptides, each sample holds one value of one of them: two parts
#   S01-S05  one peptide (the moderated t-test)
#   DECOY, ENTRAP (decoy and entrapment groups) and UNDESC (a group the protein table does not describe): no rows
#
# What R does per stratum, as STAT1's rulings say (QuantProject design/stat1/M5B_CONTRACTS_2026-11-04.md, GR-35, GR-36), with normalization off:
#   usable peptide: unique to the protein and valued in at least 2 of the stratum's samples (ruling 6);
#   a protein's usable peptides become one value per sample (summarize, below), and lm(value ~ part + group) tests them;
#   a comparison is answered when both groups have at least 2 samples with a value and R can estimate it (rulings 1, 2);
#   moderation by squeezeVar(legacy = TRUE), proteins with 2 or more usable peptides apart from those with one: for the first, the prior
#     variance follows the count (DEqMS's idea, by limma's trend); df = residual df + d0, capped at the family's sum of them;
#   means: emmeans, equal weight over parts (ruling 3); Benjamini-Hochberg per (stratum, comparison) over both
#     families' rows (ruling 4); global shift per (stratum, comparison) on every peptide of a non-decoy, non-entrapment
#     group valued in every sample of both sides (GR-27, ruling 9).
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
set.seed(20261110)

groups <- c("A", "B", "C")
values <- NULL
add <- function(tissue, protein, peptide, groupsCell, sample, y)
  values <<- rbind(values, data.frame(tissue = tissue, sample = sample, peptide = peptide, groups = groupsCell, y = y))
for (tissue in c("brain", "liver")) {
  samples <- data.frame(sample = paste0(tissue, "_", rep(groups, each = 4), 1:4), group = rep(groups, each = 4))
  protein <- function(name, npep, effect, keep = function(s, k) TRUE, drop = 0.08) {
    sdSample <- 0.15 * exp(rnorm(1, 0, 0.4)); sdNoise <- 0.1 * exp(rnorm(1, 0, 0.4))
    u <- setNames(rnorm(nrow(samples), 0, sdSample), samples$sample)
    for (k in seq_len(npep)) {
      off <- rnorm(1, 0, 1)
      for (i in seq_len(nrow(samples))) {
        s <- samples$sample[i]; g <- samples$group[i]
        if (!keep(s, k) || runif(1) < drop) next
        add(tissue, name, sprintf("%s_PEP%d", name, k), name, s, 20 + off + effect[[g]] + u[[s]] + rnorm(1, 0, sdNoise))
      }
    }
  }
  for (p in sprintf("P%02d", 1:30)) protein(p, sample(3:5, 1), list(A = 0, B = rnorm(1, 0, 0.8), C = rnorm(1, 0, 0.8)))
  for (s in samples$sample) add(tissue, "P01", "SHARED_PEP", "P01;P02", s, 21 + rnorm(1, 0, 0.1))
  protein("P31", 4, list(A = 0, B = 1, C = 2), keep = function(s, k) !grepl("_C", s))
  protein("P32", 4, list(A = 0, B = 1, C = 2), keep = function(s, k) !grepl("_A", s))
  protein("P33", 3, list(A = 0, B = 0.7, C = -0.5))
  for (s in samples$sample[samples$group == "B"]) add(tissue, "P33", "P33_ONLYB", "P33", s, 22.5 + rnorm(1, 0, 0.1))
  protein("P34", 2, list(A = 0, B = 1.2, C = 0.4), keep = function(s, k) (match(s, samples$sample) %% 2) == (k - 1), drop = 0)
  for (p in sprintf("S%02d", 1:5)) protein(p, 1, list(A = 0, B = rnorm(1, 0, 0.8), C = rnorm(1, 0, 0.8)), drop = 0.05)
  protein("DECOY", 3, list(A = 0, B = 3, C = 3))
  protein("ENTRAP", 3, list(A = 0, B = 3, C = 3))
  protein("UNDESC", 3, list(A = 0, B = 0.4, C = 0.4))
}
values$group <- substr(sub("^[a-z]+_", "", values$sample), 1, 1)

contrasts <- list(c1 = c("B", "A"), c2 = c("C", "A"), c3 = c("C", "B"))
rows <- NULL; shifts <- NULL
for (tissue in c("brain", "liver")) {
  v <- values[values$tissue == tissue, ]
  stratum <- paste0("tissue=", tissue)
  # Global shift (GR-27): eligible peptides, every sample of both sides valued (no sample here is a lost run).
  eligible <- v[!(v$groups %in% c("DECOY", "ENTRAP")), ]
  for (cid in names(contrasts)) {
    cc <- contrasts[[cid]]
    ns <- unique(v$sample[v$group == cc[1]]); ds <- unique(v$sample[v$group == cc[2]])
    diffs <- c()
    for (pep in unique(eligible$peptide)) {
      x <- eligible[eligible$peptide == pep, ]
      if (!all(ns %in% x$sample) || !all(ds %in% x$sample)) next
      diffs <- c(diffs, mean(x$y[x$sample %in% ns]) - mean(x$y[x$sample %in% ds]))
    }
    shifts <- rbind(shifts, data.frame(stratum = stratum, contrast = cid, value = fmt(if (length(diffs)) median(diffs) else NA),
                                       peptides = length(diffs)))
  }
  fits <- list()
  for (p in c(sprintf("P%02d", 1:34), sprintf("S%02d", 1:5))) {
    x <- v[v$groups == p, ]
    counts <- table(x$peptide)
    usable <- names(counts)[sapply(names(counts), function(pp) length(unique(x$sample[x$peptide == pp])) >= 2)]
    x <- x[x$peptide %in% usable, ]
    if (length(usable) == 0) next
    z <- summarize(x); z$group <- factor(x$group[match(z$sample, x$sample)], levels = groups[groups %in% x$group])
    m <- if (nlevels(z$part) > 1) lm(y ~ part + group, data = z) else lm(y ~ group, data = z)
    em <- summary(emmeans(m, ~ group)); mean_of <- setNames(em$emmean, as.character(em$group)); b <- coef(m); out <- list()
    for (cid in names(contrasts)) {
      cc <- contrasts[[cid]]
      if (sum(z$group == cc[1]) < 2 || sum(z$group == cc[2]) < 2) next
      L <- setNames(rep(0, length(b)), names(b))
      for (j in 1:2) { nm <- paste0("group", cc[j]); if (nm %in% names(L)) L[nm] <- L[nm] + c(1, -1)[j] }
      out[[cid]] <- data.frame(contrast = cid, est = sum(L * b), se = sqrt(drop(t(L) %*% vcov(m) %*% L)), mean_num = mean_of[[cc[1]]], mean_den = mean_of[[cc[2]]])
    }
    if (length(out) == 0) next
    fits[[p]] <- list(family = if (length(usable) == 1) "t" else "summary", s2 = sigma(m)^2, df = df.residual(m), count = z$count[1], ave = mean(z$y), rows = do.call(rbind, out))
  }
  for (family in c("summary", "t")) {
    members <- names(fits)[sapply(fits, function(f) f$family == family)]
    s2 <- sapply(fits[members], `[[`, "s2"); d <- sapply(fits[members], `[[`, "df")
    sq <- squeezeVar(s2, d, covariate = if (family == "summary") sapply(fits[members], `[[`, "count"), legacy = TRUE)
    s0sq <- rep_len(sq$var.prior, length(members))
    for (i in seq_along(members)) {
      f <- fits[[members[i]]]; r <- f$rows; se <- sqrt(r$se^2 / f$s2 * sq$var.post[i]); df <- min(f$df + sq$df.prior, sum(d))
      # family, s2, s2_prior, ave and count: the mean-variance diagnostic.
      rows <- rbind(rows, data.frame(stratum = stratum, protein = members[i], contrast = r$contrast, status = if (family == "t") "fitted_single_peptide" else "fitted",
        log2 = r$est, se = se, df = df, p = 2 * pt(-abs(r$est / se), df), mean_num = r$mean_num, mean_den = r$mean_den,
        family = family, s2 = f$s2, s2_prior = s0sq[i], ave = f$ave, count = f$count))
    }
  }
}
rows$p_adj <- ave(rows$p, paste(rows$stratum, rows$contrast), FUN = function(p) p.adjust(p, "BH"))
for (col in c("log2", "se", "df", "p", "p_adj", "mean_num", "mean_den", "s2", "s2_prior", "ave", "count")) rows[[col]] <- fmt(rows[[col]])
write.table(values[, c("tissue", "sample", "group", "peptide", "groups", "y")], file.path(here, "runner_values.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
values$y <- fmt(values$y)
write.table(values[, c("tissue", "sample", "group", "peptide", "groups", "y")], file.path(here, "runner_values.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rows, file.path(here, "runner_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(shifts, file.path(here, "runner_shifts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(
  paste("generated_utc", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste("R", R.version.string),
  paste("limma", as.character(packageVersion("limma")), "emmeans", as.character(packageVersion("emmeans"))),
  "script make_runner_fixtures.R (seed 20261110)", paste("rows", nrow(rows), "fitted")
), file.path(here, "PROVENANCE_runner.txt"))
cat("written", nrow(rows), "rows\n")
