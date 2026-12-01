library(limma)

# Regression test: topTreat() must pass resort.by through to topTable().

set.seed(2026)
ngenes <- 100L
nsamp <- 8L
design <- cbind(Intercept = 1, Trt = rep(c(0, 1), each = 4L))
y <- matrix(rnorm(ngenes * nsamp, sd = 0.5), ngenes, nsamp,
            dimnames = list(paste0("G", seq_len(ngenes)), NULL))
y[1:15, 5:8] <- y[1:15, 5:8] + rep(c(2.5, -2.5), length.out = 15L)

fit <- treat(lmFit(y, design), lfc = log2(1.2))

tt_none <- topTreat(fit, coef = 2, number = 10, sort.by = "p")
tt_lfc  <- topTreat(fit, coef = 2, number = 10, sort.by = "p", resort.by = "logFC")

# 1. Same top-10 gene set, but re-sorted strictly in descending logFC order
stopifnot(setequal(rownames(tt_none), rownames(tt_lfc)))
stopifnot(all(diff(tt_lfc$logFC) <= 0))
stopifnot(!identical(rownames(tt_none), rownames(tt_lfc)))

# 2. Matches topTable(..., resort.by="logFC") identically
tt_ref <- topTable(fit, coef = 2, number = 10, sort.by = "p", resort.by = "logFC")
stopifnot(identical(tt_lfc, tt_ref))

# 3. resort.by="B" still raises error
err_b <- tryCatch({
  topTreat(fit, coef = 2, number = 10, resort.by = "B")
  FALSE
}, error = function(e) grepl("resort.by B", conditionMessage(e)))
stopifnot(isTRUE(err_b))

# 4. resort.by="none" preserves base compatibility (equivalent to resort.by=NULL)
tt_resort_none <- topTreat(fit, coef = 2, number = 10, sort.by = "p", resort.by = "none")
stopifnot(identical(tt_resort_none, tt_none))
