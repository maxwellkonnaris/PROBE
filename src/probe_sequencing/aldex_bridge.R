args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("ALDEx3", quietly = TRUE)) stop("Install ALDEx3 in the R environment used by Rscript.")
desc <- utils::packageDescription("ALDEx3")
info <- c(R = R.version.string, ALDEx3 = desc$Version,
          revision = if (is.null(desc$RemoteSha)) "unknown" else desc$RemoteSha)
if (identical(args, "version")) {
  cat(paste(info, collapse = "\t"))
  quit(status = 0)
}
Y <- as.matrix(read.delim("matrix.tsv", row.names = 1, check.names = FALSE))
design <- read.delim("design.tsv", row.names = 1)
stopifnot(identical(colnames(Y), rownames(design)))
model <- ~ condition
if (args[4] == "paired") {
  design$subject <- factor(design$subject)
  model <- ~ subject + condition
}
X <- model.matrix(model, design)
if (qr(X)$rank != ncol(X) || nrow(X) <= ncol(X)) stop("Unidentifiable design")
chunks <- list()
capture_scale <- function(X, logComp, gamma) {
  s <- ALDEx3::clr.sm(X, logComp, gamma)
  Lambda <- solve(X %*% t(X), X %*% (s + colMeans(logComp, dims = 1)))
  chunks[[length(chunks) + 1L]] <<- Lambda
  s
}
set.seed(as.integer(args[1]))
fit <- ALDEx3::aldex(Y = Y, X = model, data = design, method = "lm", n.cores = 1,
                    nsample = as.integer(args[2]), scale = capture_scale,
                    gamma = as.numeric(args[3]), streamsize = 256, test = "t.HC3",
                    p.adjust.method = "BH", onesided = FALSE,
                    return.pars = c("X", "estimate", "std.error", "p.val", "p.val.adj", "df"))
i <- match("condition", rownames(fit$X))
stopifnot(!is.na(i), identical(colnames(fit$p.val), rownames(Y)),
          identical(colnames(fit$p.val.adj), rownames(Y)), nrow(Y) == dim(fit$estimate)[2],
          dim(fit$estimate)[3] == as.integer(args[2]),
          identical(dim(fit$std.error), dim(fit$estimate)),
          identical(dimnames(fit$estimate)[[1]], rownames(fit$X)),
          identical(dimnames(fit$std.error)[[1]], rownames(fit$X)),
          identical(dimnames(fit$estimate)[[2]], rownames(Y)),
          identical(dimnames(fit$std.error)[[2]], rownames(Y)))
beta <- fit$estimate[i, , ]
se <- fit$std.error[i, , ]
se[se < 0] <- NA_real_
mu <- rowMeans(beta)
mc_sd <- apply(beta, 1, sd)
Lambda <- do.call(cbind, chunks)
stopifnot(ncol(Lambda) == ncol(beta))
adjusted <- sweep(beta, 2, Lambda[i, ], "-")
# ALDEx3 1.0.2 uses N - P in fflm but does not expose df in its result.
df <- fit[["df"]]
if (is.null(df)) df <- nrow(X) - ncol(X)
if (length(dim(df)) == 3L) df <- df[i, , ]
stopifnot(length(df) == 1L || identical(dim(df), dim(beta)))

mixture_limits <- function(j) {
  b <- beta[j, ]
  s <- se[j, ]
  nu <- if (length(df) == 1L) df else df[j, ]
  if (any(!is.finite(c(b, s, nu))) || any(nu <= 0)) return(c(NA_real_, NA_real_))
  endpoint <- function(prob) {
    bounds <- range(b + s * qt(prob, nu))
    if (bounds[1] == bounds[2]) return(bounds[1])
    cdf <- function(x) {
      z <- pt((x - b) / s, nu)
      z[s == 0] <- as.numeric(x >= b[s == 0])
      mean(z) - prob
    }
    if (cdf(bounds[1]) >= 0) return(bounds[1])
    if (cdf(bounds[2]) <= 0) return(bounds[2])
    uniroot(cdf, bounds, tol = 1e-10)$root
  }
  c(endpoint(0.025), endpoint(0.975))
}
limits <- vapply(seq_len(nrow(beta)), mixture_limits, numeric(2))
res <- data.frame(id = rownames(Y), mean_log2_effect = mu,
                  mean_hc3_se = rowMeans(se), mc_effect_sd = mc_sd,
                  effect = rowMeans(adjusted), var_samples = rowMeans(se^2),
                  var_counts = apply(adjusted, 1, sd)^2, var_scale = as.numeric(args[3])^2,
                  lower_95 = limits[1, ], upper_95 = limits[2, ],
                  p = fit$p.val[i, ], p_adj_bh = fit$p.val.adj[i, ])
for (name in names(res)[-1]) res[[name]][!is.finite(res[[name]])] <- NA_real_
if (!any(is.finite(res$p))) stop("No estimable ALDEx3 tests")
write.table(res, "result.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
packages <- sort(loadedNamespaces())
info <- c(info, packages = paste(paste(packages, vapply(packages, function(x) {
  as.character(utils::packageVersion(x))
}, character(1)), sep = "="), collapse = ","))
writeLines(paste(names(info), info, sep = "\t"), "runtime.tsv")
