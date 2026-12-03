# Reference fits for the nine runner problems of RobustStabilityTests (robuststab_*.tsv, PROVENANCE_robuststab.txt), under
# QuantProject ROBUSTSTAB's rules (ruled 2026-11-30), fitted as mzLib's differential runner fits them: robust, with only
# the random terms the data can estimate (STAT1 ruling 16).
#
# Run ONCE, by hand, to (re)generate robuststab_r_results.tsv and robuststab_r_weights.tsv beside this script:
#   E:/Programs/R-4.6.1/bin/Rscript.exe make_robuststab_fixtures.R
# R is never a build, runtime or test dependency: the C# tests read the committed TSVs only.
#
# The rules, written here from the plan (QuantProject design/robuststab/PLAN.md sections 2 and 3a), not from mzLib's code:
# - Random terms: the sample when no individual is given; else the individual alone when each individual has one sample
#   among the values, else the individual and the sample within it. A term needs at least 2 levels and fewer levels than
#   values (lme4's checks), else it is left out (inner term first).
# - w, the within-level residual df of a single term: n - p - q + b (n values, p fixed columns, q levels of the term, b the
#   design columns constant within every level). With no term, w = n - p. With two terms, w is not defined.
# - (b1) A single term at w <= 0 is left out: the fixed part by least squares (lm), and then w = n - p.
# - (b2) No reweighting at w <= 4: the plain fit.
# - Reweighting: msqrob2 1.20.0's weights, MASS::psi.huber(r / mad(r, 0)) on the response residuals r, refitted from
#   scratch with the weights in the call, until no weight changes by more than 1e-8 between rounds (from the second round
#   on), within 1,000 rounds; else one round (GR-22 as amended 2026-11-03).
# - A fit that settles on a degenerate point, with a weight below 1e-6, counts as not settled: one round (ruled
#   2026-11-30, after ROBUSTSTAB's second stop, with only its weight test kept on 2026-12-01).
# - The noise floor (PLAN section 7, ruled 2026-12-02): a fit that reaches the 1,000-round cap with no weight changed by
#   more than 1e-5 in any of its last 100 rounds (each compared with the round before) has settled, on its last round's
#   weights and fit, unless a weight is below 1e-6 (then one round, as above); any other fit at the cap takes one round.
# - REML, bobyqa rhoend 1e-12, as every robust fixture of mzLib's.
# SIM1884 (REQ-QP-15's simulated protein whose settling was decided by row order before the noise floor) is fitted too.

suppressPackageStartupMessages({ library(lme4); library(MASS) })
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(script) == 1) dirname(normalizePath(script)) else getwd()
fmt <- function(v) ifelse(is.na(v), "NA", sprintf("%.17g", v))
ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(rhobeg = 0.2, rhoend = 1e-12, maxfun = 1e5),
                    check.conv.singular = "ignore", check.conv.grad = "ignore", calc.derivs = FALSE)
maxitRob <- 1000; tolWeights <- 1e-8; minWithinDf <- 5; degenerateWeight <- 1e-6
tolFloor <- 1e-5; floorRounds <- 100

fitWith <- function(f, d, terms, w) {
  d$w <- w
  if (length(terms) == 0) lm(f, data = d, weights = w) else lme4::lmer(f, data = d, weights = w, REML = TRUE, control = ctrl)
}

fitOne <- function(feature) {
  raw <- read.delim(file.path(here, sprintf("robuststab_%s.tsv", feature)), colClasses = "character")
  cc <- grep("^c[0-9]+$", names(raw), value = TRUE)
  d <- data.frame(y = as.numeric(raw$response))
  for (k in cc) d[[k]] <- as.numeric(raw[[k]])
  lev <- as.integer(raw$level)
  nl <- if (any(lev >= 0)) max(lev) + 1 else 0
  for (k in seq_len(nl) - 1) d[[sprintf("n%d", k)]] <- as.numeric(lev == k)
  d$sample <- raw$sample
  n <- nrow(d); p <- length(cc) + nl
  levelsOf <- function(x) length(unique(x))
  estimable <- function(x) levelsOf(x) >= 2 && levelsOf(x) < n
  # the terms the labels call for, then lme4's checks
  terms <- list()
  if (all(nchar(raw$individual) == 0)) {
    terms <- list(sample = d$sample)
  } else {
    d$individual <- raw$individual
    oneEach <- all(tapply(d$sample, d$individual, function(s) length(unique(s)) == 1))
    terms <- if (oneEach) list(individual = d$individual) else
      list(individual = d$individual, indsample = paste(d$individual, d$sample, sep = ":"))
  }
  if (length(terms) == 2 && !estimable(terms$indsample)) terms$indsample <- NULL
  else if (length(terms) == 2 && !estimable(terms$individual)) terms$individual <- NULL
  if (length(terms) == 1 && !estimable(terms[[1]])) terms <- list()
  within <- function(labels) {
    b <- sum(sapply(cc, function(k) all(tapply(d[[k]], labels, function(v) length(unique(v)) == 1))))
    n - p - levelsOf(labels) + b
  }
  leftOutAt <- NA
  if (length(terms) == 1) {
    w1 <- within(terms[[1]])
    if (w1 <= 0) { leftOutAt <- w1; terms <- list() }
  }
  w <- if (length(terms) == 0) n - p else if (length(terms) == 1) within(terms[[1]]) else NA
  for (nm in names(terms)) d[[nm]] <- terms[[nm]]
  fixed <- paste(c(cc, if (nl > 0) sprintf("n%d", seq_len(nl) - 1)), collapse = " + ")
  random <- if (length(terms)) paste0(" + ", paste(sprintf("(1 | %s)", names(terms)), collapse = " + ")) else ""
  f <- as.formula(paste("y ~ 0 +", fixed, random))

  model <- fitWith(f, d, terms, rep(1, n))
  weights <- rep(1, n); it <- 0; converged <- NA; fellBack <- NA; degenerate <- NA; atFloor <- NA
  reweighted <- is.na(w) || w >= minWithinDf
  if (reweighted) {
    previous <- rep(1, n); converged <- FALSE; degenerate <- FALSE; atFloor <- FALSE; first <- NULL
    quiet <- 0; changes <- numeric(0)
    while (it < maxitRob) {
      it <- it + 1
      r <- d$y - fitted(model)
      weights <- MASS::psi.huber(r / mad(r, 0))
      change <- max(abs(weights - previous)); previous <- weights
      changes[it] <- change
      if (it == 1) first <- weights
      model <- fitWith(f, d, terms, weights)
      if (it > 1 && change <= tolWeights) {
        degenerate <- min(weights) < degenerateWeight
        converged <- !degenerate
        break
      }
      quiet <- if (it > 1 && change <= tolFloor) quiet + 1 else 0
    }
    # At the cap, a fit at its noise floor has settled on its last round's weights and fit, unless degenerate.
    if (!converged && !degenerate && it == maxitRob && quiet >= floorRounds) {
      atFloor <- TRUE
      degenerate <- min(weights) < degenerateWeight
      converged <- !degenerate
    }
    if (it == maxitRob)
      cat(sprintf("%s at the cap: largest weight change in the last %d rounds %.3g (%d quiet rounds); %s\n", feature,
                  floorRounds, max(tail(changes, floorRounds)), quiet,
                  if (converged) "settled at its noise floor" else if (atFloor) "degenerate at its noise floor: one round" else "one round"))
    fellBack <- !converged
    if (!converged) { weights <- first; model <- fitWith(f, d, terms, weights) }
  }
  beta <- if (length(terms)) fixef(model) else coef(model)
  sigma2 <- sigma(model)^2
  structure <- if (length(terms) == 0) "None" else if (length(terms) == 2) "IndividualAndSample" else
    if (names(terms) == "sample") "Sample" else "Individual"
  list(result = data.frame(feature = feature, structure = structure, term_left_out_at = fmt(leftOutAt),
                           within_df = fmt(w), reweighted = reweighted, iterations = it, converged = converged,
                           fell_back = fellBack, degenerate = degenerate, at_noise_floor = atFloor, sigma2 = fmt(sigma2),
                           t(setNames(fmt(beta[cc]), cc)), check.names = FALSE),
       weights = data.frame(feature = feature, row = seq_len(n) - 1, weight = fmt(weights)))
}

features <- c("Q9HAD4", "Q9BSJ6", "Q92544", "Q8BPE4", "Q6L8Q7", "Q9H0H0", "Q6P566", "Q15323", "P50990",
              "Q9JJA4", "O88876", "Q64735", "Q3UTJ2-2", "A7RDN6", "P84089", "Q3TVA9", "SIM1884")
fits <- lapply(features, fitOne)
results <- do.call(rbind, lapply(fits, function(x) {
  r <- x$result; for (k in sprintf("c%d", 0:6)) if (!k %in% names(r)) r[[k]] <- "NA"; r }))
write.table(results, file.path(here, "robuststab_r_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, lapply(fits, function(x) x$weights)), file.path(here, "robuststab_r_weights.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(results[, 1:10])
writeLines(c(
  sprintf("generated_utc %s UTC", format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC")),
  sprintf("R %s", R.version.string),
  sprintf("lme4 %s; MASS %s", packageVersion("lme4"), packageVersion("MASS")),
  "script make_robuststab_fixtures.R",
  "robuststab_r_results.tsv, robuststab_r_weights.tsv: the runner problems (robuststab_*.tsv, SIM1884 included) fitted under ROBUSTSTAB's rules as the script's header states (the noise floor since 2026-12-02), written from QuantProject's plan, not from mzLib's code; lm for a fit with no random term, lme4::lmer REML (bobyqa rhoend 1e-12) otherwise"),
  file.path(here, "PROVENANCE_robuststab_r.txt"))
