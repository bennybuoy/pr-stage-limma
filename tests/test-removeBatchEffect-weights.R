library(limma)

# Regression test: removeBatchEffect() must honor weights stored in an EList/MAList
# (e.g. from voom / voomWithQualityWeights), matching ?removeBatchEffect docs,
# without breaking duplicate-spot MAList objects (printer$ndups > 1), data.frames,
# partial-argument weights overrides, or unclassed getEAWP lists with design = NULL.

set.seed(123)
ngenes <- 50L
nsamp <- 12L
batch <- factor(rep(c("B1", "B2"), each = 6L))
group <- factor(rep(c("Ctrl", "Trt"), times = 6L))
design <- model.matrix(~ group)

E <- matrix(rnorm(ngenes * nsamp, mean = 8, sd = 0.5), ngenes, nsamp)
E[, batch == "B2"] <- E[, batch == "B2"] + 2.0
# Inject an extreme corrupted observation in sample 12 with tiny precision weight
E[1, 12] <- E[1, 12] + 30.0
W <- matrix(1, ngenes, nsamp)
W[1, 12] <- 1e-4

v <- new("EList", list(E = E, weights = W))

# 1. Passing EList must match passing E + explicit weights=W
res_elist <- removeBatchEffect(v, batch = batch, design = design)
res_explicit <- removeBatchEffect(v$E, batch = batch, design = design, weights = v$weights)
stopifnot(max(abs(res_elist - res_explicit)) < 1e-12)

# 2. Must differ substantially from unweighted fit on corrupted gene 1
res_unw <- removeBatchEffect(v$E, batch = batch, design = design)
stopifnot(max(abs(res_elist[1, ] - res_unw[1, ])) > 2.0)

# 3. Explicit weights via ... (exact, NULL, and partial-match wei=/weight=) must override v$weights
res_override <- removeBatchEffect(v, batch = batch, design = design, weights = matrix(1, ngenes, nsamp))
stopifnot(max(abs(res_override - res_unw)) < 1e-12)
res_override_null <- removeBatchEffect(v, batch = batch, design = design, weights = NULL)
stopifnot(max(abs(res_override_null - res_unw)) < 1e-12)
res_override_wei <- removeBatchEffect(v, batch = batch, design = design, wei = matrix(1, ngenes, nsamp))
stopifnot(max(abs(res_override_wei - res_unw)) < 1e-12)
res_override_weight <- removeBatchEffect(v, batch = batch, design = design, weight = matrix(1, ngenes, nsamp))
stopifnot(max(abs(res_override_weight - res_unw)) < 1e-12)

# 4. Numeric matrix, numeric data.frame, and no-batch early return unchanged
res_mat <- removeBatchEffect(E, batch = batch, design = design)
stopifnot(max(abs(res_mat - res_unw)) < 1e-12)
res_df <- removeBatchEffect(as.data.frame(E), batch = batch, design = design)
stopifnot(max(abs(res_df - res_unw)) < 1e-12)
res_nobatch <- removeBatchEffect(v)
stopifnot(identical(res_nobatch, E))

# 5. Duplicate-spot MAList (printer$ndups = 2) must preserve full row count (16 x 12)
#    both without and with correlation=..., and must still honor MA$weights.
M <- E[1:16, , drop = FALSE]
W_ma <- W[1:16, , drop = FALSE]
ma <- new("MAList", list(M = M, A = M, weights = W_ma, printer = list(ndups = 2L, spacing = 1L)))
res_ma <- removeBatchEffect(ma, batch = batch, design = design)
res_ma_exp <- removeBatchEffect(M, batch = batch, design = design, weights = W_ma)
stopifnot(identical(dim(res_ma), dim(M)))
stopifnot(max(abs(res_ma - res_ma_exp)) < 1e-12)

res_ma_cor <- removeBatchEffect(ma, batch = batch, design = design, correlation = 0.5)
stopifnot(identical(dim(res_ma_cor), dim(M)))
stopifnot(max(abs(res_ma_cor - res_ma_exp)) < 1e-12)

# 6. Unclassed getEAWP list (ncol(x) == NULL) with design = NULL works and honors weights
raw_list <- list(M = M, weights = W_ma)
res_list_nodesign <- suppressMessages(removeBatchEffect(raw_list, batch = batch))
res_list_exp <- suppressMessages(removeBatchEffect(M, batch = batch, weights = W_ma))
stopifnot(identical(dim(res_list_nodesign), dim(M)))
stopifnot(max(abs(res_list_nodesign - res_list_exp)) < 1e-12)
