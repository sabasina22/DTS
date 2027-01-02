# Random samples against the exact distribution, by several tests per case:
# chi-square, Kolmogorov-Smirnov, Cramer-von Mises, the number of draws in the
# upper tail, the generating function, and correlation of consecutive draws.
# consistency.R runs the chi-square test over a larger grid of parameters.
# The plots are in the "simulation-checks" vignette.

library(DTS)
source(system.file("gof", "gof.R", package = "DTS"))

family_wise_error <- 1e-3
max_x <- 150

tempering <- list(
  "discrete-stable" = list(numeric()),
  "discrete-truncated-stable" = list(0.5, 5),
  "discrete-pRDTS" = list(c(0.5, 1), c(2, 0.5)),
  "poisson-tweedie" = list(0.1, 1, 5),
  "exp-tempering" = list(0.5, 5, 1000),
  "beta-prime-tempering" = list(c(2, 1), c(1.5, 3, 5)),
  "Pareto-tempering" = list(1.5, 5)
)

p_values <- list()
seed <- 0
for (tf in names(tempering)) for (tp in tempering[[tf]])
  for (alpha in c(0.3, 0.7)) for (zt in c(FALSE, TRUE)) {
    label <- sprintf("%s, tp = %s, alpha = %g, zt = %s", tf,
                     paste(deparse(tp), collapse = ""), alpha, zt)
    eta <- 1
    p <- ddts(0:max_x, alpha, eta, tp, tf, zt)
    pgf <- dts_pgf(alpha, eta, tp, tf, zt)

    # The exact probabilities against the independent generating function.
    # Terms beyond max_x are below 0.8^150, about 3e-15.
    for (s in c(0.1, 0.5, 0.8)) {
      if (!isTRUE(abs(sum(s^(0:max_x) * p) - pgf(s)) < 1e-8)) {
        stop("ddts() disagrees with the generating function: ", label)
      }
    }

    seed <- seed + 1
    set.seed(seed)
    p_values[[label]] <- gof_tests(rdts(20000, alpha, eta, tp, tf, zt = zt), p, pgf)
  }

for (lambda in c(0.05, 0.5, 0.999, 1, 3, 20)) {
  set.seed(seed <- seed + 1)
  p_values[[sprintf("zero-truncated Poisson, lambda = %g", lambda)]] <-
    gof_tests(rztp(20000, lambda), dztp(0:max_x, lambda), ztp_pgf(lambda))
}

p_values <- do.call(rbind, p_values)
tested <- sum(!is.na(p_values))
bad <- which(!is.na(p_values) & p_values < family_wise_error / tested, arr.ind = TRUE)
if (nrow(bad) > 0) {
  print(data.frame(case = rownames(p_values)[bad[, 1]],
                   test = colnames(p_values)[bad[, 2]], p = p_values[bad]))
  stop(nrow(bad), " of ", tested, " goodness-of-fit tests failed")
}
cat(tested, "goodness-of-fit tests passed for", nrow(p_values), "cases\n")
cat("Smallest p-value of each test:\n")
print(signif(apply(p_values, 2, min, na.rm = TRUE), 2))

# Large counts: more than half of these draws are above 172, where the exact
# probabilities were once NaN. The generating function is almost 0 here.
set.seed(1)
large <- gof_tests(rdts(20000, 0.5, 20, 20, "discrete-truncated-stable"),
                   ddts(0:1000, 0.5, 20, 20, "discrete-truncated-stable"),
                   dts_pgf(0.5, 20, 20, "discrete-truncated-stable"))
stopifnot(large[names(large) != "generating_function"] > 1e-4)

# Pareto tempering is beta-prime tempering with rho = 1, in the far tail too. The
# sampler once used an approximation that made very large values too rare.
for (beta in c(0.2, 1.5)) {
  set.seed(1)
  pareto <- rdts(20000, 0.1, 1, beta, "Pareto-tempering")
  set.seed(1)
  stopifnot(identical(pareto, rdts(20000, 0.1, 1, c(beta, 1), "beta-prime-tempering")))
}

# The tests must be able to fail. Each one sees a sample it should reject.
set.seed(1)
p <- ddts(0:max_x, 0.5, 1, 1)
pgf <- dts_pgf(0.5, 1, 1, "poisson-tweedie")
wrong_eta <- gof_tests(rdts(20000, 0.5, 1.1, 1), p, pgf)
x <- rdts(20000, 0.5, 1, 1)
sorted_sample <- gof_tests(sort(x), p, pgf)
heavier_tail <- gof_tests(ifelse(runif(20000) < 0.01, x + 10, x), p, pgf)
stopifnot(
  wrong_eta[c("chi_square", "kolmogorov_smirnov", "cramer_von_mises",
              "generating_function")] < 1e-5,
  sorted_sample["independence"] < 1e-5,
  heavier_tail["tail"] < 1e-5,
  # Known 5% and 1% critical values of the Cramer-von Mises limit
  abs(cvm_p_value(0.46136) - 0.05) < 1e-4, abs(cvm_p_value(0.74346) - 0.01) < 1e-4
)
