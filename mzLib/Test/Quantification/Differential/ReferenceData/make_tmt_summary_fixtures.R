# The isobaric protein summary (IsobaricProteinSummary; QuantProject REQ-QP-15 PLAN 6k) end to end against R: medpolish, limma and lme4.
# Two plexes of six sample channels (three A, three B), each injected twice; 44 proteins.
#   tmt_summary_values.tsv   one row per ion and plex run: reporter intensities, 0 = not measured
#   tmt_summary_results.tsv  layout "once" (injection 1 only): limma on the summaries. A protein with one usable ion in one run is moderated
#                            apart (STAT1 M5b ruling 6). layout "twice" (both injections): lmer's estimate with a random term for the sample.
# Rscript make_tmt_summary_fixtures.R <out dir>
suppressPackageStartupMessages({library(limma); library(lme4)})
out <- commandArgs(TRUE)[1]; set.seed(20261208)
P <- 44; FLOOR <- 20; runs <- expand.grid(techrep=1:2, plex=1:2); group <- rep(c("A","B"), each=3)
v <- list(); load <- matrix(rnorm(24, 0, .3), 4, 6)
for (p in 1:P) {
  effect <- if (p <= 6) c(1,-1)[p %% 2 + 1] * (.4 + .1*p) else 0
  sample <- matrix(rnorm(12, 0, .15), 2, 6)                                                # plex x channel: the sample's own level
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

summaries <- function(v) {
  x <- as.matrix(v[,5:10]); keep <- rowSums(x > 0) > 2; v <- v[keep,]; y <- log2(ifelse(x[keep,] > 0, x[keep,], NA)); run <- paste(v$plex, v$techrep)
  med <- sapply(split(seq_len(nrow(v)), run), function(i) apply(y[i,,drop=FALSE], 2, median, na.rm=TRUE)); target <- median(med)
  for (r in unique(run)) y[run == r,] <- sweep(y[run == r,,drop=FALSE], 2, med[,r] - target)
  z <- list()
  for (r in unique(run)) {
    S <- t(sapply(split(which(run == r), v$protein[run == r]), function(i) {
      m <- suppressWarnings(medpolish(y[i,,drop=FALSE], eps=.01, maxiter=10, trace.iter=FALSE, na.rm=TRUE)); s <- m$overall + m$col; s[colSums(!is.na(y[i,,drop=FALSE])) == 0] <- NA; s }))
    full <- S[rowSums(is.na(S)) == 0,]; stopifnot(nrow(full) >= FLOOR)
    z[[r]] <- sweep(S, 2, apply(full - rowMeans(full), 2, median))
  }
  list(z=z, usable=table(v$protein))
}
once <- summaries(v[v$techrep == 1,]); prot <- sprintf("P%02d",1:P)
Y <- sapply(once$z, function(S) S[match(prot, rownames(S)),], simplify=FALSE); Y <- do.call(cbind, Y); rownames(Y) <- prot
plex <- factor(rep(1:2, each=6)); g <- factor(rep(group, 2)); one <- prot %in% names(once$usable)[once$usable == 1]
row <- function(layout, protein, b, se, df, p) data.frame(layout, protein, estimate=b, se, df, p)
lim <- function(Y, X) { f <- suppressWarnings(eBayes(lmFit(Y, X), legacy=TRUE)); j <- ncol(X)
  row("once", rownames(Y), f$coefficients[,j], (f$stdev.unscaled*sqrt(f$s2.post))[,j], f$df.total, f$p.value[,j]) }
stopifnot(all(is.na(Y[one,7:12])))
res <- rbind(lim(Y[!one,], model.matrix(~plex+g)), lim(Y[one,1:6], model.matrix(~g[1:6])))
res$q <- p.adjust(res$p, "BH")
both <- summaries(v)
tw <- do.call(rbind, lapply(names(both$z), function(r) { S <- both$z[[r]]; k <- strsplit(r," ")[[1]][1]
  data.frame(protein=rep(rownames(S), 6), y=as.vector(S), run=r, smp=paste(k, rep(1:6, each=nrow(S))), g=rep(group, each=nrow(S))) }))
tw <- tw[!is.na(tw$y),]
for (p in intersect(prot, tw$protein)) { d <- tw[tw$protein == p,]
  f <- if (length(unique(d$run)) > 1) lmer(y ~ run + g + (1|smp), d, control=lmerControl(check.conv.singular="ignore")) else next
  res <- rbind(res, cbind(row("twice", p, fixef(f)[["gB"]], NA, NA, NA), q=NA)) }
num <- function(x) ifelse(is.na(x), "NaN", sprintf("%.15g", x))
res[,3:7] <- lapply(res[,3:7], num)
write.table(res, file.path(out,"tmt_summary_results.tsv"), sep="\t", quote=FALSE, row.names=FALSE, eol="\n")
writeLines(c("tmt_summary_values.tsv and tmt_summary_results.tsv were written by make_tmt_summary_fixtures.R (seed 20261208).",
  R.version.string, paste("limma", packageVersion("limma")), paste("lme4", packageVersion("lme4"))), file.path(out,"PROVENANCE_tmt_summary.txt"))
