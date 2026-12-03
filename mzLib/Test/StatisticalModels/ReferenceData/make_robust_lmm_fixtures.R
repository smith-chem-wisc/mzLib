# Reference values for NestedMixedModel's ROBUST option (STAT1 milestone M3b; QuantProject GR-22, ROBUSTSTAB):
# msqrob2 1.20.0's robust weights (.robust_fitting), reweighted until they settle, then Satterthwaite df and the
# MSstatsTMT-style moderation of GR-21 on the final weighted fit.
#
# Run ONCE, by hand, to (re)generate the fixtures beside this script:
#   Rscript make_robust_lmm_fixtures.R
# R is never a build, runtime or test dependency: the C# tests read the committed TSVs only.
#
# The loop takes msqrob2's weights, with QuantProject ROBUSTSTAB's stopping rule and threshold (ruled 2026-11-30):
#   weights <- MASS::psi.huber(resid(model) / mad(resid(model), 0)); refit; stop when no weight changed by more than 1e-8
#   from the round before (from the second round on), within 1,000 rounds,
# where msqrob2 stops on |pwrss_old - pwrss| / pwrss_old <= 1e-6 (after one round by default). Each refit is done from
# scratch (see robustFit for why).
# A fit with one random term and 4 or fewer residual df within its levels (w = n - p - q + b: n values, p fixed columns, q
# levels of the term, b the design columns constant within every level) is not reweighted: the plain REML fit.
# At the cap, reweighting at its noise floor (no weight changed by more than 1e-5 in each of its last 100 rounds) has
# settled, on its last round's weights and fit, unless a weight is below 1e-6 (QuantProject ROBUSTSTAB, ruled 2026-12-02).
# Reweighting that does not settle within the cap falls back to msqrob2's default, ONE round (GR-22 as amended
# 2026-11-03): the weights from the unweighted fit's residuals, one weighted fit, then lmerTest and moderation on it.
# Data: the M3a scenarios, with about 6% of values pushed 2-4 log2 units away (outliers); "not_reweighted" (2-peptide
# proteins on 4 samples, w 1 to 3: under msqrob2's rule this was the "fallback" scenario, the same ten proteins);
# "fallback" (3-peptide proteins on 4 samples, about 20% outliers: w 4 to 6, some reaching the cap: one falls back, one
# settles at its noise floor); and "set" (one SETTEST1 set model, which never settles).

suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(limma); library(MASS); library(msqrob2) })
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(script) == 1) dirname(normalizePath(script)) else getwd()
fmt <- function(v) ifelse(is.na(v), "NaN", ifelse(is.infinite(v), ifelse(v > 0, "Inf", "-Inf"), sprintf("%.17g", v)))
put <- function(df, name) write.table(df, file.path(here, name), sep = "\t", quote = FALSE, row.names = FALSE)
ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(rhobeg = 0.2, rhoend = 1e-12, maxfun = 1e5),
                    check.conv.singular = "ignore", check.conv.grad = "ignore", calc.derivs = FALSE)
maxitRob <- 1000; tolWeights <- 1e-8; minWithinDf <- 5
# The noise floor (QuantProject ROBUSTSTAB, ruled 2026-12-02): at the cap, a fit whose weights changed by at most
# tolFloor in each of its last floorRounds rounds has settled on its last round, unless a weight is below degenerateWeight.
tolFloor <- 1e-5; floorRounds <- 100; degenerateWeight <- 1e-6
tolRob <- 1e-6  # msqrob2's own tol, passed to .robust_fitting in oneRoundCheck (one round: it is never reached)

seed <- 20261009
set.seed(seed)

scenario <- function(name) {
  if (name == "nested") {
    samples <- data.frame(sample = sprintf("s%02d", 1:12), individual = sprintf("m%d", rep(1:6, each = 2)),
                          condition = rep(c("A", "B"), 6), genotype = rep(c("wt", "ko"), each = 6))
    common <- cbind(intercept = 1, conditionB = as.numeric(samples$condition == "B"),
                    genotypeko = as.numeric(samples$genotype == "ko"))
    contrasts <- rbind(conditionB = c(0, 1, 0), genotypeko = c(0, 0, 1), sum = c(0, 1, 1))
    random <- "(1 | individual) + (1 | individual:sample)"
  } else if (name %in% c("not_reweighted", "fallback")) {
    # STAT1's protein model on the smallest design it fits: 2 + 2 samples, one random intercept per sample.
    samples <- data.frame(sample = sprintf("s%02d", 1:4), individual = NA, condition = rep(c("A", "B"), each = 2))
    common <- cbind(intercept = 1, conditionB = as.numeric(samples$condition == "B"))
    contrasts <- rbind(conditionB = c(0, 1))
    colnames(contrasts) <- colnames(common)
    return(list(name = name, samples = samples, common = common, conditionRows = list(c(0, 1)),
                contrasts = contrasts, random = "(1 | sample)"))
  } else {
    samples <- data.frame(sample = sprintf("s%02d", 1:12), individual = NA,
                          group = rep(c("A", "B", "C"), each = 4))
    common <- cbind(intercept = 1, groupB = as.numeric(samples$group == "B"), groupC = as.numeric(samples$group == "C"))
    contrasts <- rbind(groupB = c(0, 1, 0), groupC = c(0, 0, 1), C_vs_B = c(0, -1, 1))
    random <- "(1 | sample)"
  }
  colnames(contrasts) <- colnames(common)
  list(name = name, samples = samples, common = common, conditionRows = list(c(0, 1, 0), c(0, 0, 1)),
       contrasts = contrasts, random = random)
}

simulate <- function(sc, P, peptides = NULL, rate = 0.06) {
  n <- nrow(sc$samples)
  rows <- NULL
  for (p in seq_len(P)) {
    k <- if (is.null(peptides)) sample(3:6, 1) else peptides
    beta <- c(rnorm(1, 22, 1.5), rnorm(ncol(sc$common) - 1, 0, 0.5))
    pep <- c(0, rnorm(k - 1, 0, 1))
    tauInd <- c(0.15, 0.4, 0.25)[(p %% 3) + 1]
    tauSam <- c(0.3, 0.1, 0.2)[(p %% 3) + 1]
    sigma <- sqrt(0.08 * 4 / rchisq(1, 4))
    ind <- if (all(is.na(sc$samples$individual))) rep(0, n) else rnorm(6, 0, tauInd)[as.integer(factor(sc$samples$individual))]
    sam <- rnorm(n, 0, tauSam)
    for (j in seq_len(k)) {
      y <- drop(sc$common %*% beta) + pep[j] + ind + sam + rnorm(n, 0, sigma)
      out <- runif(n) < rate
      y[out] <- y[out] + sample(c(-1, 1), sum(out), TRUE) * runif(sum(out), 2, 4)
      y[runif(n) < 0.05] <- NA
      rows <- rbind(rows, data.frame(protein = sprintf("p%03d", p), peptide = sprintf("pep%d", j),
                                     sample = sc$samples$sample, y = y))
    }
  }
  rows
}

# msqrob2's weights in a loop with two changes. ROBUSTSTAB's stopping rule on the weights (above), and each round
# refits FROM SCRATCH (lmer with the weights in the call) instead of lme4::refit, which warm-starts from the previous theta. On this data the warm start stayed stuck at theta = 0 on two
# proteins (sample_only p016: REML 57.664840794 vs 57.664346682 fitted afresh; p023: 51.287 vs 51.092), so its later
# weights were built on a sub-optimal fit. The weight rule is msqrob2's unchanged. A fresh fit
# with weights in the call is also what lmerTest needs: it rebuilds its deviance from the call, and weights injected
# into the frame (as msqrob2 does) are invisible to it (p001: df 171 on 44 observations).
#
# Reweighting that does not settle within maxitRob rounds falls back to ONE round (GR-22 as amended 2026-11-03), which is
# what msqrob2 does by default (maxitRob = 1): weights from the UNWEIGHTED fit's residuals, then one weighted fit, made
# here from scratch with those weights in the call. That those weights are msqrob2's own is checked against
# msqrob2:::.robust_fitting(model, maxitRob = 1) on the same unweighted lme4 fit (oneRoundCheck).
# withinDf: the fit's within-level residual df, NA with two random terms (then it is always reweighted).
robustFit <- function(f, d, withinDf = NA, label = "") {
  model <- lmerTest::lmer(f, data = d, REML = TRUE, control = ctrl)
  if (!is.na(withinDf) && withinDf < minWithinDf)
    return(list(model = model, weights = rep(1, nrow(d)), iterations = 0, converged = NA, reweighted = FALSE))
  previous <- rep(1, nrow(d))
  it <- 0; converged <- FALSE; first <- NULL; quiet <- 0; atFloor <- FALSE; changes <- numeric(0)
  fit <- model
  while (it < maxitRob) {
    it <- it + 1
    res <- resid(fit)
    d$w <- MASS::psi.huber(res / mad(res, 0))
    change <- max(abs(d$w - previous)); previous <- d$w
    changes[it] <- change
    if (it == 1) first <- d$w
    # lme4 in the rounds (the same fit lmerTest wraps, faster); lmerTest refits the final weights below.
    fit <- lme4::lmer(f, data = d, weights = w, REML = TRUE, control = ctrl)
    # The first round's weights are compared with no weights at all; from the second on, with the round before.
    if (it > 1 && change <= tolWeights) { converged <- TRUE; break }
    quiet <- if (it > 1 && change <= tolFloor) quiet + 1 else 0
  }
  # At the cap, a fit at its noise floor has settled on its last round's weights and fit, unless degenerate.
  if (!converged && it == maxitRob && quiet >= floorRounds) {
    atFloor <- TRUE
    converged <- min(d$w) >= degenerateWeight
  }
  if (it == maxitRob)
    cat(sprintf("  %s at the cap: largest weight change in the last %d rounds %.3g (%d quiet rounds); %s\n", label, floorRounds,
                max(tail(changes, floorRounds)), quiet,
                if (converged) "settled at its noise floor" else if (atFloor) "degenerate at its noise floor: one round" else "one round"))
  if (!converged) {
    d$w <- first
    oneRoundCheck(f, d, first)
  }
  model <- lmerTest::lmer(f, data = d, weights = w, REML = TRUE, control = ctrl)
  list(model = model, weights = d$w, iterations = it, converged = converged, reweighted = TRUE, atFloor = atFloor)
}

# The within-level residual df of a protein's values d under a scenario with ONE random term, the sample: n - p - q + b.
# NA for the nested scenario (two random terms).
withinDf <- function(sc, d) {
  if (sc$random != "(1 | sample)") return(NA)
  common <- sc$common[match(d$sample, sc$samples$sample), , drop = FALSE]
  p <- ncol(common) + nlevels(droplevels(d$peptide)) - 1
  q <- length(unique(d$sample))
  b <- sum(apply(common, 2, function(x) all(tapply(x, d$sample, function(v) length(unique(v)) == 1))))
  nrow(d) - p - q + b
}
# msqrob2 1.20.0 with maxitRob = 1, as .noridge_msqrobLmer calls it: an lme4 fit whose frame weights are set to 1, then
# .robust_fitting(model, 1, pwrss, tol). Its weights must be the fallback's exactly. Its own refit warm-starts (lme4::refit),
# so its fixed effects are reported beside the fresh fit's, not compared.
oneRoundCheck <- function(f, d, weights) {
  m0 <- lme4::lmer(f, data = d, REML = TRUE, control = ctrl)
  m0@frame$`(weights)` <- rep(1, nrow(m0@frame))
  ms <- msqrob2:::.robust_fitting(m0, 1, m0@devcomp$cmp["pwrss"], tolRob)
  diff <- max(abs(ms@frame$`(weights)` - weights))
  stopifnot(diff < 1e-12)
  d$w <- weights
  fresh <- lme4::lmer(f, data = d, weights = w, REML = TRUE, control = ctrl)
  oneRound[[length(oneRound) + 1]] <<- c(weights = diff, fixef = max(abs(fixef(ms) - fixef(fresh))))
}
oneRound <- list()
run <- function(sc, P, peptides = NULL, keep = NULL, rate = 0.06) {
  long <- simulate(sc, P, peptides, rate)
  put(data.frame(sc$samples, sc$common, check.names = FALSE), sprintf("rlmm_%s_samples.tsv", sc$name))
  put(data.frame(contrast = rownames(sc$contrasts), sc$contrasts, check.names = FALSE), sprintf("rlmm_%s_contrasts.tsv", sc$name))

  fits <- list(); weightRows <- NULL
  for (prot in unique(long$protein)) {
    d <- merge(long[long$protein == prot & !is.na(long$y), ], sc$samples, by = "sample")
    d <- d[order(d$peptide, d$sample, method = "radix"), ]
    d$peptide <- factor(d$peptide, levels = sort(unique(d$peptide), method = "radix"))
    for (cn in colnames(sc$common)[-1]) d[[cn]] <- sc$common[match(d$sample, sc$samples$sample), cn]
    terms <- paste(colnames(sc$common)[-1], collapse = " + ")
    f <- as.formula(sprintf("y ~ %s + peptide + %s", terms, sc$random))
    wdf <- withinDf(sc, d)
    rb <- tryCatch(robustFit(f, d, wdf, paste(sc$name, prot)), error = function(e) { message(prot, ": ", conditionMessage(e)); NULL })
    if (is.null(rb)) next
    fit <- rb$model
    p <- ncol(sc$common)
    vc <- as.data.frame(VarCorr(fit))
    getv <- function(g) { v <- vc$vcov[vc$grp == g]; if (length(v)) v else NA }
    sig2 <- sigma(fit)^2
    L <- matrix(0, length(sc$conditionRows), length(fixef(fit)))
    for (r in seq_along(sc$conditionRows)) L[r, 1:p] <- sc$conditionRows[[r]]
    cdf <- sapply(seq_len(nrow(sc$contrasts)), function(i) {
      l <- numeric(length(fixef(fit))); l[1:p] <- sc$contrasts[i, ]; contest(fit, l, joint = FALSE)$df })
    fits[[prot]] <- list(beta = fixef(fit)[1:p], unsc = as.matrix(vcov(fit))[1:p, 1:p] / sig2, sig2 = sig2,
                         ind = getv("individual"), sam = if (sc$name == "nested") getv("individual:sample") else getv("sample"),
                         reml = REMLcrit(fit), denDf = contest(fit, L, joint = TRUE)$DenDF, cdf = cdf,
                         iterations = rb$iterations, converged = rb$converged, reweighted = rb$reweighted, withinDf = wdf,
                         atFloor = if (is.null(rb$atFloor)) NA else rb$atFloor)
    weightRows <- rbind(weightRows, data.frame(protein = prot, peptide = as.character(d$peptide), sample = d$sample,
                                               weight = fmt(rb$weights)))
  }
  if (!is.null(keep)) {
    kept <- keep(fits)
    fits <- fits[kept]; long <- long[long$protein %in% kept, ]; weightRows <- weightRows[weightRows$protein %in% kept, ]
  }
  put(data.frame(protein = long$protein, peptide = long$peptide, sample = long$sample, y = fmt(long$y)),
      sprintf("rlmm_%s_values.tsv", sc$name))
  put(weightRows, sprintf("rlmm_%s_weights.tsv", sc$name))

  prots <- names(fits)
  s2 <- sapply(prots, function(q) fits[[q]]$sig2); dd <- sapply(prots, function(q) fits[[q]]$denDf)
  sv <- squeezeVar(s2, dd, legacy = TRUE)
  totalDf <- sum(dd)
  out <- NULL
  for (i in seq_along(prots)) {
    q <- prots[i]; F <- fits[[q]]; post <- sv$var.post[i]
    for (k in seq_len(nrow(sc$contrasts))) {
      cc <- sc$contrasts[k, ]
      est <- sum(cc * F$beta)
      se <- sqrt(drop(t(cc) %*% F$unsc %*% cc) * post)
      dfp <- min(F$cdf[k] + sv$df.prior, totalDf)
      t <- est / se
      qt975 <- qt(0.975, dfp)
      out <- rbind(out, data.frame(
        protein = q, contrast = rownames(sc$contrasts)[k], estimate = fmt(est), df_satterthwaite = fmt(F$cdf[k]),
        se = fmt(se), df = fmt(dfp), t = fmt(t), p = fmt(2 * pt(-abs(t), dfp)),
        ci_low = fmt(est - qt975 * se), ci_high = fmt(est + qt975 * se),
        sigma2 = fmt(F$sig2), var_individual = fmt(F$ind), var_sample = fmt(F$sam), reml = fmt(F$reml),
        variance_df = fmt(F$denDf), s2_post = fmt(post), df_prior = fmt(sv$df.prior),
        iterations = F$iterations, converged = F$converged, reweighted = F$reweighted, within_df = F$withinDf,
        at_noise_floor = F$atFloor))
    }
  }
  out$adj_p <- NA
  for (cn in unique(out$contrast)) { w <- out$contrast == cn; out$adj_p[w] <- fmt(p.adjust(as.numeric(out$p[w]), "BH")) }
  put(out, sprintf("rlmm_%s_results.tsv", sc$name))
  put(do.call(rbind, lapply(prots, function(q) data.frame(protein = q, t(fmt(as.vector(fits[[q]]$unsc)))))),
      sprintf("rlmm_%s_unscaled.tsv", sc$name))
  its <- sapply(prots, function(q) fits[[q]]$iterations)
  rew <- sapply(prots, function(q) fits[[q]]$reweighted)
  conv <- sapply(prots, function(q) isTRUE(fits[[q]]$converged))
  cat(sc$name, ": ", length(prots), " of ", P, " kept; not reweighted (w <= 4) ", sum(!rew), "; reweighted ", sum(rew),
      ", iterations ", if (any(rew)) paste0(min(its[rew]), "-", max(its[rew])) else "none", ", converged ", sum(conv),
      ", fell back to one round ", sum(rew & !conv), "; df.prior ", sv$df.prior, "\n", sep = "")
}

run(scenario("nested"), 30)
run(scenario("sample_only"), 30)
# 2-peptide proteins on 4 samples (w 1 to 3), the case where msqrob2's rule most often never settled (QuantProject's
# STAT1 measurement, 2026-11-03): until ROBUSTSTAB the "fallback" scenario, chosen then as the first 4 of 600 that never
# settled and the first 6 that settled within 40 rounds. The same random numbers give the same 600 proteins, and the same
# ten are kept; none is reweighted now (w <= 4), so they test the plain fit a robust request gives there.
run(scenario("not_reweighted"), 600, peptides = 2, keep = function(fits) {
  kept <- c("p001", "p002", "p003", "p004", "p005", "p006", "p039", "p203", "p237", "p289")
  stopifnot(all(kept %in% names(fits)), !any(sapply(fits[kept], function(x) x$reweighted)))
  kept
})
# 3-peptide proteins on 4 samples with about 20% outlying values: w 6 when complete, 5 or 4 with missing values. A few
# reach the 1,000-round cap without settling by the weights test (QuantProject ROBUSTSTAB's search: 2 of 262 at w >= 5;
# none in this script's first 547 reweighted proteins, so 3,000 are drawn). Kept: the first 4 that reach the cap (at
# least 2, and at least one falling back to one round, so the fall-back path stays tested; since the noise floor, ruled
# 2026-12-02, one at its floor settles there instead), the first 3 that settle within 200 rounds at w = 5 and at w >= 6
# (so no kept protein sits near the cap, where R and C# could fall either side of it), and the first 2 at w = 4, not
# reweighted.
run(scenario("fallback"), 3000, peptides = 3, rate = 0.2, keep = function(fits) {
  its <- sapply(fits, function(x) x$iterations); rew <- sapply(fits, function(x) x$reweighted)
  conv <- sapply(fits, function(x) isTRUE(x$converged)); w <- sapply(fits, function(x) x$withinDf)
  capped <- names(fits)[rew & its == maxitRob]
  never <- capped[!conv[capped]]
  cat("fallback: ", length(capped), " of ", sum(rew), " reweighted reach the cap; ", length(never),
      " of them fall back to one round\n", sep = "")
  stopifnot(length(capped) >= 2, length(never) >= 1, all(w[capped] >= minWithinDf))
  five <- head(names(fits)[conv & its <= 200 & w == 5], 3); six <- head(names(fits)[conv & its <= 200 & w >= 6], 3)
  four <- head(names(fits)[!rew & w == 4], 2)
  stopifnot(length(five) == 3, length(six) == 3, length(four) == 2)
  sort(c(head(capped, 4), five, six, four), method = "radix")
})

# "set": the set model of SETTEST1 S2's AnIncompleteMember_StaysInTheEstimate_AndBlocksSupported (mzLib
# Test/Quantification/Differential/SetTestModelTests.cs). Three members of two peptides each over o1, o2 (old) and y1, y2
# (young), the third member missing at o2; each second peptide 0.4 higher with a fixed jitter. Fixed: per member an
# intercept, old, and its second peptide; random: (1 | sample) + (1 | sample:member), which NestedMixedModel fits as
# individual = sample, sample = member. Reweighting never settles (R cycles for all 1,000 rounds), so it falls back.
setRun <- function() {
  jitter <- c(0.03, -0.05, 0.02, -0.01, 0.04, -0.03)
  four <- c("o1", "o2", "y1", "y2")
  shifted <- function(s) c(20 + s, 21 + s, 20.5, 20.7)
  vals <- list(G1 = shifted(0.05), G2 = shifted(-0.05), G3 = c(20, NA, 20.5, 20.7))
  rows <- NULL
  for (k in seq_along(vals)) for (pp in 1:2) for (i in 1:4) {
    v <- if (pp == 1) vals[[k]][i] else vals[[k]][i] + 0.4 + jitter[(i - 1 + k - 1) %% 6 + 1]
    if (!is.na(v)) rows <- rbind(rows, data.frame(member = names(vals)[k],
                                                  peptide = paste0(names(vals)[k], "PEP", c("A", "B")[pp]), sample = four[i], y = v))
  }
  g <- match(rows$member, names(vals))
  X <- matrix(0, nrow(rows), 9)
  for (r in seq_len(nrow(rows))) {
    X[r, 2 * g[r] - 1] <- 1
    X[r, 2 * g[r]] <- as.numeric(startsWith(rows$sample[r], "o"))
    if (endsWith(rows$peptide[r], "B")) X[r, 6 + g[r]] <- 1
  }
  common <- paste0(rep(names(vals), each = 2), c(":intercept", ":old"))
  colnames(X) <- c(paste0("common_", common), paste0("nuisance_", names(vals), ":PEPB"))
  d <- rows; d$sm <- paste(d$sample, d$member, sep = ":"); d$X <- X
  rb <- robustFit(y ~ 0 + X + (1 | sample) + (1 | sm), d)
  stopifnot(!rb$converged, rb$iterations == maxitRob)
  fit <- rb$model
  contrasts <- rbind(old_mean = c(0, 1, 0, 1, 0, 1) / 3, G1_old = c(0, 1, 0, 0, 0, 0), G3_old = c(0, 0, 0, 0, 0, 1))
  colnames(contrasts) <- common
  vc <- as.data.frame(VarCorr(fit))
  sig2 <- sigma(fit)^2
  out <- do.call(rbind, lapply(rownames(contrasts), function(cn) {
    l <- c(contrasts[cn, ], 0, 0, 0)
    ct <- contest(fit, l, joint = FALSE)
    data.frame(contrast = cn, estimate = fmt(ct$Estimate), se = fmt(ct$`Std. Error`), df_satterthwaite = fmt(ct$df),
               sigma2 = fmt(sig2), var_sample = fmt(vc$vcov[vc$grp == "sample"]), var_sample_member = fmt(vc$vcov[vc$grp == "sm"]),
               reml = fmt(REMLcrit(fit)), iterations = rb$iterations, converged = rb$converged)
  }))
  put(data.frame(rows[, c("member", "peptide", "sample")], y = fmt(rows$y), apply(X, 2, fmt), check.names = FALSE),
      "rlmm_set_values.tsv")
  put(data.frame(contrast = rownames(contrasts), contrasts, check.names = FALSE), "rlmm_set_contrasts.tsv")
  put(data.frame(rows[, c("member", "peptide", "sample")], weight = fmt(rb$weights)), "rlmm_set_weights.tsv")
  put(out, "rlmm_set_results.tsv")
  cat("set: ", nrow(rows), " values; ", rb$iterations, " rounds, not settled; one round down-weights ", sum(rb$weights < 1),
      ", min weight ", min(rb$weights), "; old_mean ", out$estimate[1], " df ", out$df_satterthwaite[1], "\n", sep = "")
}
setRun()

checks <- do.call(rbind, oneRound)
cat("one-round fallbacks checked against msqrob2:::.robust_fitting(maxitRob = 1): ", nrow(checks),
    "; largest weight difference ", max(checks[, "weights"]), "; largest fixef difference of msqrob2's warm-started refit vs the fresh fit ",
    max(checks[, "fixef"]), "\n", sep = "")

writeLines(c(
  sprintf("generated_utc %s", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  sprintf("R %s", R.version.string),
  sprintf("lme4 %s; lmerTest %s; limma %s; MASS %s; msqrob2 %s", packageVersion("lme4"), packageVersion("lmerTest"),
          packageVersion("limma"), packageVersion("MASS"), packageVersion("msqrob2")),
  sprintf("seed %d", seed),
  "script make_robust_lmm_fixtures.R",
  "robust loop = msqrob2 1.20.0's weights (psi.huber k = 1.345 on resid / mad(res, 0)) with QuantProject ROBUSTSTAB's rule (ruled 2026-11-30): stop when no weight changes by more than 1e-8 between rounds, cap 1,000, each round refitted from scratch with weights in the call; at the cap, a fit whose weights changed by at most 1e-5 in each of its last 100 rounds has settled at its noise floor, on its last round, unless a weight is below 1e-6 (ruled 2026-12-02; at_noise_floor in the results); then lmerTest + squeezeVar(legacy) as GR-21",
  "one random term with 4 or fewer residual df within its levels (w = n - p - q + b; rlmm_not_reweighted_*, two proteins of rlmm_fallback_*) = not reweighted, the plain REML fit",
  "not settled within the cap and not at its noise floor (some of rlmm_fallback_*, rlmm_set_*) = one round, as msqrob2's default maxitRob = 1 (GR-22 as amended 2026-11-03): weights from the unweighted fit's residuals, identical to msqrob2:::.robust_fitting(maxitRob = 1)'s, then a fresh weighted fit with those weights in the call",
  sprintf("one-round fallbacks: %d, each checked against msqrob2:::.robust_fitting; largest weight difference %.3g; msqrob2's warm-started refit vs the fresh fit, largest fixef difference %.3g",
          nrow(checks), max(checks[, "weights"]), max(checks[, "fixef"]))
), file.path(here, "PROVENANCE_robust_lmm.txt"))
