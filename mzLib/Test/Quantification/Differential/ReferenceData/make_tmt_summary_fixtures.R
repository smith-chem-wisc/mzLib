# The isobaric protein summary (ProteinSummary; QuantProject REQ-QP-15 PLAN 6k, GR-35) end to end against R: medpolish and limma.
# Two plexes of six sample channels (three A, three B), each injected twice; 44 proteins.
#   tmt_summary_values.tsv   one row per ion and plex run: reporter intensities, 0 = not measured
#   tmt_summary_results.tsv  layout "once" (injection 1 only) and "twice" (both, polished together): limma on the summaries, the prior variance
#                            following the mean number of ion values behind a protein value. A protein with one usable ion in one run is
#                            moderated apart, with one prior variance (STAT1 M5b ruling 6).
# Rscript make_tmt_summary_fixtures.R <out dir>
suppressPackageStartupMessages(library(limma))
out <- commandArgs(TRUE)[1]; set.seed(20261208)
P <- 44; FLOOR <- 20; runs <- expand.grid(techrep=1:2, plex=1:2); group <- rep(c("A","B"), each=3)
v <- list(); load <- matrix(rnorm(24, 0, .3), 4, 6)
for (p in 1:P) {
  effect <- if (p <= 6) c(1,-1)[p %% 2 + 1] * (.4 + .1*p) else 0
  sample <- matrix(rnorm(12, 0, .15*exp(rnorm(1, 0, .6))), 2, 6)                                                # plex x channel: the sample's own level
  ions <- if (p > 40) 1 else 2 + p %% 4
  base <- runif(ions, 9, 16)
  for (r in seq_len(nrow(runs))) {
    k <- runs$plex[r]; t <- runs$techrep[r]
    if (p %in% c(7, 41:44) && k == 2) next                                                 # seen in plex 1 only
    for (i in seq_len(ions)) {
      y <- base[i] + rnorm(1, 0, .4) + effect*(group == "B") + sample[k,] + load[r,] + rnorm(6, 0, .2)
      x <- 2^y
      if (p %in% 8:12) x[runif(6) < .25] <- 0                                              # missing values
      if (p == 13 && i == 1) x[3:6] <- 0                                                   # two channels: dropped by the few-channel rule
      if (p == 14) x[if (t == 1) 2 else 5] <- 0                                            # no ion has a value in one sample of the run
      if (p == 15 && i == 1) x[4] <- x[4] * 16                                             # an outlying ion
      v[[length(v)+1]] <- data.frame(protein=sprintf("P%02d",p), ion=sprintf("P%02dION%d",p,i), plex=k, techrep=t, t(signif(x,10)))
    }
  }
}
v <- do.call(rbind, v); names(v)[5:10] <- paste0("c",1:6)
write.table(v, file.path(out,"tmt_summary_values.tsv"), sep="\t", quote=FALSE, row.names=FALSE, eol="\n")

results <- function(layout, v) {
  x <- as.matrix(v[,5:10]); keep <- rowSums(x > 0) > 2; v <- v[keep,]; y <- log2(ifelse(x[keep,] > 0, x[keep,], NA)); run <- paste(v$plex, v$techrep)
  med <- sapply(split(seq_len(nrow(v)), run), function(i) apply(y[i,,drop=FALSE], 2, median, na.rm=TRUE)); target <- median(med)
  for (r in unique(run)) y[run == r,] <- sweep(y[run == r,,drop=FALSE], 2, med[,r] - target)
  prot <- sprintf("P%02d",1:P)
  Y <- do.call(cbind, lapply(1:2, function(k) {
    S <- t(sapply(prot, function(p) { i <- which(v$plex == k & v$protein == p); if (!length(i)) return(rep(NA, 6))
      m <- suppressWarnings(medpolish(y[i,,drop=FALSE], eps=.01, maxiter=10, trace.iter=FALSE, na.rm=TRUE)); s <- m$overall + m$col; s[colSums(!is.na(y[i,,drop=FALSE])) == 0] <- NA; s }))
    full <- S[rowSums(is.na(S)) == 0,]; stopifnot(nrow(full) >= FLOOR)
    sweep(S, 2, apply(full - rowMeans(full), 2, median)) }))
  count <- log2(sapply(prot, function(p) sum(!is.na(y[v$protein == p,]))) / rowSums(!is.na(Y))); one <- prot %in% names(which(table(v$protein) == 1))
  plex <- factor(rep(1:2, each=6)); g <- factor(rep(group, 2))
  lim <- function(i) t(sapply(i, function(q) { u <- !is.na(Y[q,]); X <- if (length(unique(plex[u])) > 1) model.matrix(~plex[u]+g[u]) else model.matrix(~g[u]); f <- lm.fit(X, Y[q,u]); d <- sum(u) - ncol(X)
    c(b=unname(f$coefficients[ncol(X)]), s2=sum(f$residuals^2)/d, d=d, u=chol2inv(f$qr$qr)[ncol(X),ncol(X)]) }))
  do.call(rbind, lapply(split(seq_along(prot), one), function(i) { f <- lim(i); q <- squeezeVar(f[,"s2"], f[,"d"], covariate=if (!one[i[1]]) count[i], legacy=TRUE)
    se <- sqrt(q$var.post*f[,"u"]); df <- pmin(f[,"d"] + q$df.prior, sum(f[,"d"])); data.frame(layout, protein=prot[i], estimate=f[,"b"], se, df, p=2*pt(-abs(f[,"b"]/se), df)) }))
}
res <- do.call(rbind, lapply(c("once","twice"), function(l) { r <- results(l, if (l == "once") v[v$techrep == 1,] else v); r$q <- p.adjust(r$p, "BH"); r }))
num <- function(x) ifelse(is.na(x), "NaN", sprintf("%.15g", x))
res[,3:7] <- lapply(res[,3:7], num)
write.table(res, file.path(out,"tmt_summary_results.tsv"), sep="\t", quote=FALSE, row.names=FALSE, eol="\n")
writeLines(c("tmt_summary_values.tsv and tmt_summary_results.tsv were written by make_tmt_summary_fixtures.R (seed 20261208).",
  R.version.string, paste("limma", packageVersion("limma"))), file.path(out,"PROVENANCE_tmt_summary.txt"))
