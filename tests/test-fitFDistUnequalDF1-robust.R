library(limma)

# Regression test: fitFDistUnequalDF1(..., robust=TRUE) must recompute FStat and
# RightP using the Step-2 robust scale (s20) and df2 from outpw before computing
# ProbNotOutlier and df2.shrunk, and forward span into Recall().

set.seed(7)
ngenes <- 2000L
df1 <- sample(c(16, 18, 20), ngenes, replace = TRUE)
x <- rf(ngenes, df1 = df1, df2 = 25)
out_idx <- 1:16
x[out_idx] <- x[out_idx] * 12

fit <- fitFDistUnequalDF1(x, df1 = df1, robust = TRUE)
stopifnot(!is.null(fit$df2.shrunk))
stopifnot(fit$df2 > 20)

# Verify exact Step-2 recomputed RightP / ProbNotOutlier / df2.shrunk invariant
FStat2 <- x / fit$scale
RightP2 <- pf(FStat2, df1 = df1, df2 = fit$df2, lower.tail = FALSE)
r2 <- rank(FStat2)
UniformP2 <- (ngenes - r2 + 0.5) / ngenes
ProbNotOutlier2 <- pmin(RightP2 / UniformP2, 1)

# Previously stale Step-1 RightP left outlier #1 at df2.shrunk = 2.55 (only 22 shrunk);
# recomputed Step-2 RightP shrinks outlier #1 to ~0.51 and flags >100 right-tail genes.
stopifnot(fit$df2.shrunk[1] < 0.7)
stopifnot(sum(fit$df2.shrunk < fit$df2) > 100L)

# Exact match against Step-2 monotonic posterior df2 formula
i_min <- which.min(RightP2)
df2_out <- log(0.5) / log(RightP2[i_min]) * fit$df2
new_lp <- pf(FStat2[i_min], df1 = df1[i_min], df2 = df2_out, lower.tail = FALSE, log.p = TRUE)
df2_out <- log(0.5) / new_lp * df2_out
stopifnot(abs(fit$df2.outlier - df2_out) < 1e-12)

df2_shr <- ProbNotOutlier2 * fit$df2 + (1 - ProbNotOutlier2) * df2_out
o <- order(RightP2)
dfo <- df2_shr[o]
m <- cumsum(dfo) / seq_len(ngenes)
imin <- which.min(m)
dfo[1:imin] <- m[imin]
df2_shr[o] <- cummax(dfo)
stopifnot(max(abs(fit$df2.shrunk - df2_shr)) < 1e-12)

# Verify custom span is forwarded into Step-2 Recall() by matching an explicit
# Step-2 weighted refit with span = 0.2 (fails on unpatched devel where Step 2
# dropped span and fell back to the default span).
covar <- seq(1, 10, length.out = ngenes)
x_tr <- x * exp(0.8 * sin(2 * covar))
custom_span <- 0.2
out1 <- fitFDistUnequalDF1(x_tr, df1 = df1, covariate = covar, span = custom_span, robust = FALSE)
FStat1 <- x_tr / out1$scale
RightP1 <- pf(FStat1, df1 = df1, df2 = out1$df2, lower.tail = FALSE)
LeftP1 <- 1 - RightP1
if (min(LeftP1) < 0.001) {
  ii <- (LeftP1 < 0.001)
  LeftP1[ii] <- pf(FStat1[ii], df1 = df1[ii], df2 = out1$df2, lower.tail = TRUE)
}
FDR1 <- p.adjust(2 * pmin(LeftP1, RightP1), method = "BH")
FDR1[FDR1 > 0.3] <- 1
out2_ref <- fitFDistUnequalDF1(x_tr, df1 = df1, covariate = covar, span = custom_span,
                               robust = FALSE, prior.weights = FDR1)
fit_sp <- fitFDistUnequalDF1(x_tr, df1 = df1, covariate = covar, span = custom_span, robust = TRUE)
stopifnot(max(abs(fit_sp$scale - out2_ref$scale)) < 1e-12)
stopifnot(abs(fit_sp$df2 - out2_ref$df2) < 1e-12)

# Non-robust path unchanged
fit_nr <- fitFDistUnequalDF1(x, df1 = df1, robust = FALSE)
stopifnot(is.null(fit_nr$df2.shrunk), is.finite(fit_nr$scale), is.finite(fit_nr$df2))
