library(tinytest)
library(brar)

## invalid inputs should throw errors
expect_error(oc_brar_binomial(nsim = 1, n = 10, p = c(0.2, 0.4)))
expect_error(oc_brar_binomial(nsim = 5, n = 10, p = c(0.2, 0.4), level = 1))
expect_error(oc_brar_binomial(nsim = 5, n = 10, p = c(0.2, 0.4),
                              method = "exact"))
expect_error(oc_brar_binomial(nsim = 5, n = 10, p = c(0.2, 0.4), progress = 1))
expect_error(oc_brar_binomial(nsim = 5, n = 10, p = c(0.2, 0.4),
                              keep_results = "yes"))
expect_error(oc_brar_normal(nsim = 1, n = 10, mu = c(0, 1)))

## output of binary outcomes with K = 2 treatment groups
set.seed(42)
oc <- oc_brar_binomial(nsim = 20, n = 30, p = c(0.2, 0.4, 0.6),
                       keep_results = TRUE)
res <- attr(oc, "results")
get <- function(measure) oc$estimate[oc$measure == measure]
expect_equal(names(oc), c("measure", "group", "estimate", "mcse", "nsim"))
expect_equal(oc$measure,
             c("mean outcome", rep("mean sample size", 3), rep("bias", 2),
               rep("coverage", 2), rep("rejection rate", 2),
               "equal rand. fallback rate"))
expect_equal(nrow(res), 20)
expect_equal(res$n0 + res$n1 + res$n2, rep(30, 20))
expect_equal(attr(oc, "settings")$nsim, 20)
expect_equal(attr(oc, "settings")$method, "wald")

## summaries agree with the results of the individual trials
expect_equal(get("mean outcome"), mean(res$mean_outcome))
expect_equal(get("mean sample size"),
             unname(colMeans(res[,c("n0", "n1", "n2")])))
expect_equal(get("bias"),
             c(mean(res$est1, na.rm = TRUE) - 0.2,
               mean(res$est2, na.rm = TRUE) - 0.4))
expect_equal(get("coverage"),
             c(mean(res$lower1 < 0.2 & res$upper1 > 0.2, na.rm = TRUE),
               mean(res$lower2 < 0.4 & res$upper2 > 0.4, na.rm = TRUE)))
expect_equal(get("rejection rate"),
             c(mean(res$lower1 > 0, na.rm = TRUE),
               mean(res$lower2 > 0, na.rm = TRUE)))

## binomial Monte Carlo standard error for coverage and rejection rate
prop <- oc[oc$measure %in% c("coverage", "rejection rate"),]
expect_equal(prop$mcse, sqrt(prop$estimate*(1 - prop$estimate)/prop$nsim))

## results are only returned if requested
set.seed(42)
oc2 <- oc_brar_binomial(nsim = 20, n = 30, p = c(0.2, 0.4, 0.6))
expect_null(attr(oc2, "results"))
expect_equal(oc2$estimate, oc$estimate)

## trials without estimates are excluded
oc <- oc_brar_binomial(nsim = 4, n = 1, p = c(0.2, 0.4))
expect_equal(oc$nsim[oc$measure == "rejection rate"], 0)

## Wald and Wilson intervals, the latter compared with the example of
## Newcombe (1998), 56/70 versus 48/80
wald <- brar:::probdiff(s = c(48, 56), n = c(80, 70), level = 0.95,
                        method = "wald")
se <- sqrt(0.8*0.2/70 + 0.6*0.4/80)
expect_equal(unname(wald), 0.2 + c(0, -1, 1)*qnorm(0.975)*se)
wilson <- brar:::probdiff(s = c(48, 56), n = c(80, 70), level = 0.95,
                          method = "wilson")
expect_equal(unname(wilson), c(0.2, 0.0524, 0.3339), tolerance = 1e-3)

## normal outcomes
set.seed(42)
oc <- oc_brar_normal(nsim = 10, n = 30, mu = c(0, 1), keep_results = TRUE)
res <- attr(oc, "results")
expect_equal(oc$estimate[oc$measure == "bias"], mean(res$est1) - 1)
expect_equal(oc$estimate[oc$measure == "rejection rate"], mean(res$lower1 > 0))
expect_equal(attr(oc, "settings")$mu, c(0, 1))

## t confidence interval of a single trial
set.seed(1)
oc <- oc_brar_normal(nsim = 2, n = 30, mu = c(0, 1), keep_results = TRUE)
set.seed(1)
dat <- sim_brar_normal(n = 30, mu = c(0, 1))
ci <- confint(lm(y ~ factor(group), data = dat))[2,]
expect_equal(unname(unlist(attr(oc, "results")[1, c("lower1", "upper1")])),
             unname(ci))
