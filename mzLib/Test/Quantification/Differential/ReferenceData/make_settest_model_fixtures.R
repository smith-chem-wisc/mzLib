# Reference values for SETTEST1's set model (QuantProject DEF-DIFF-SET-MODEL v2, DATA-DEFINITIONS v3.51): each member's peptides by
# medpolish to one value per sample; the members' values averaged per sample by lm(value ~ member + sample); those ~ the design.
#
# Run ONCE, by hand, to (re)generate the fixtures beside this script:
#   E:/Programs/R-4.6.1/bin/Rscript.exe make_settest_model_fixtures.R
# R is never a build, runtime or test dependency: the C# tests read the committed TSVs only.

options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(script) == 1) dirname(normalizePath(script)) else getwd()
fmt <- function(v) sprintf("%.17g", v)
put <- function(df, name) write.table(df, file.path(here, name), sep = "	", quote = FALSE, row.names = FALSE)

seed <- 20261026
set.seed(seed)

scenario <- function(name) {
  if (name == "balanced") {
    samples <- data.frame(sample = sprintf("s%02d", 1:8), group = rep(c("young", "old"), each = 4), treatment = "none")
    peptides <- c(3, 2, 4, 3); missing <- 0; context <- FALSE
  } else if (name == "missing") {
    samples <- data.frame(sample = sprintf("s%02d", 1:10), group = rep(c("young", "old"), 5), treatment = "none")
    peptides <- c(3, 4, 2); missing <- 0.12; context <- FALSE
  } else {
    samples <- data.frame(sample = sprintf("s%02d", 1:12), group = rep(c("young", "old"), 6),
                          treatment = rep(c("a", "b"), each = 6))
    peptides <- c(1, 2, 3, 4, 5); missing <- 0.05; context <- TRUE
  }
  list(name = name, samples = samples, peptides = peptides, missing = missing, context = context)
}

simulate <- function(sc) {
  n <- nrow(sc$samples); old <- as.numeric(sc$samples$group == "old"); trt <- as.numeric(sc$samples$treatment == "b")
  shared <- rnorm(n, 0, 0.35)                                       # (1 | sample): every member moves together
  rows <- NULL
  for (m in seq_along(sc$peptides)) {
    mu <- rnorm(1, 22, 1.2); effect <- rnorm(1, 0.6, 0.4); te <- if (sc$context) rnorm(1, 0, 0.5) else 0
    own <- rnorm(n, 0, 0.25)                                        # (1 | sample:member)
    for (k in seq_len(sc$peptides[m])) {
      pep <- if (k == 1) 0 else rnorm(1, 0, 0.8)
      y <- mu + effect * old + te * trt + pep + shared + own + rnorm(n, 0, 0.2)
      if (sc$missing > 0) y[runif(n) < sc$missing] <- NA
      rows <- rbind(rows, data.frame(member = sprintf("G%d", m), peptide = sprintf("G%dpep%d", m, k),
                                     sample = sc$samples$sample, y = y))
    }
  }
  if (sc$name == "missing") rows$y[rows$member == "G2" & rows$sample == "s03"] <- NA   # one member gone from one sample
  rows[!is.na(rows$y), ]
}

# One member's value per sample: the overall effect plus each sample's.
polish <- function(d) {
  x <- tapply(d$y, list(d$peptide, d$sample), identity)
  p <- medpolish(x[rowSums(!is.na(x)) >= 2, , drop = FALSE], eps = 0.01, maxiter = 10, trace.iter = FALSE, na.rm = TRUE)
  data.frame(member = d$member[1], sample = names(p$col), value = p$overall + p$col)
}

run <- function(sc) {
  d <- simulate(sc)
  d <- d[order(d$member, d$peptide, d$sample, method = "radix"), ]
  put(sc$samples, sprintf("settest_model_%s_samples.tsv", sc$name))
  put(data.frame(member = d$member, peptide = d$peptide, sample = d$sample, y = fmt(d$y)), sprintf("settest_model_%s_values.tsv", sc$name))

  v <- do.call(rbind, lapply(split(d, d$member), polish))
  v <- v[!is.na(v$value), ]
  b <- coef(lm(value ~ 0 + member + sample, v))
  set <- merge(sc$samples, data.frame(sample = sort(unique(v$sample)), value = mean(b[grep("^member", names(b))]) + c(0, b[grep("^sample", names(b))])))
  set$group <- relevel(factor(set$group), "young")
  fit <- if (sc$context) lm(value ~ group + treatment, set) else lm(value ~ group, set)
  s <- summary(fit)$coefficients["groupold", ]
  if (sc$missing == 0) {   # nothing missing: the plain average, and the average of the members' own changes
    stopifnot(all.equal(set$value, as.numeric(tapply(v$value, v$sample, mean)[set$sample])),
              all.equal(unname(s[1]), mean(sapply(split(merge(v, sc$samples), ~ member), function(m) diff(tapply(m$value, m$group, mean)[c("young", "old")])))))
  } else stopifnot(max(abs(set$value - as.numeric(tapply(v$value, v$sample, mean)[set$sample]))) > (sc$name == "missing") * 0.1)
  list(result = data.frame(scenario = sc$name, estimate = fmt(s[1]), se = fmt(s[2]), df = df.residual(fit), sigma2 = fmt(sigma(fit)^2),
                           members = length(unique(d$member)), peptides = length(unique(d$peptide)), values = nrow(v)),
       values = data.frame(scenario = sc$name, sample = set$sample, value = fmt(set$value)))
}

out <- lapply(c("balanced", "missing", "context"), function(name) run(scenario(name)))
put(do.call(rbind, lapply(out, `[[`, "result")), "settest_model_results.tsv")
put(do.call(rbind, lapply(out, `[[`, "values")), "settest_model_set_values.tsv")
print(do.call(rbind, lapply(out, `[[`, "result")))

writeLines(c(
  sprintf("generated_utc %s UTC", format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC")),
  sprintf("R %s; base R only (medpolish, lm)", R.version.string),
  sprintf("seed %d", seed),
  "script make_settest_model_fixtures.R"),
  file.path(here, "PROVENANCE_settest_model.txt"))
