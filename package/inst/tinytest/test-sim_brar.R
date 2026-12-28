library(tinytest)
library(brar)

## invalid inputs should throw errors
expect_error(sim_brar_binomial(n = 0, p = c(0.2, 0.4)))
expect_error(sim_brar_binomial(n = 10, p = 0.2)) # only one group
expect_error(sim_brar_binomial(n = 10, p = c(0.2, 1.4)))
expect_error(sim_brar_binomial(n = 10, p = c(0.2, 0.4), pH0 = -0.1))
expect_error(sim_brar_binomial(n = 10, p = c(0.2, 0.4), burnin = -1))
expect_error(sim_brar_normal(n = 10, mu = 0)) # only one group
expect_error(sim_brar_normal(n = 10, mu = c(0, 1), sd = 0))
expect_error(sim_brar_normal(n = 10, mu = c(0, 1, 2), psigma = diag(1)))

## output of binary outcomes with K = 2 treatment groups
set.seed(42)
dat <- sim_brar_binomial(n = 30, p = c(0.2, 0.4, 0.6), burnin = 9)
prand <- as.matrix(dat[,c("prand0", "prand1", "prand2")])
expect_equal(names(dat), c("id", "group", "y", "prand0", "prand1", "prand2",
                           "note"))
expect_equal(nrow(dat), 30)
expect_true(all(dat$group %in% 0:2))
expect_true(all(dat$y %in% 0:1))
expect_equal(unname(rowSums(prand)), rep(1, 30))
expect_equal(attr(dat, "settings")$p, c(0.2, 0.4, 0.6))

## equal randomization during burn-in
expect_equal(unname(prand[1:9,]), matrix(1/3, nrow = 9, ncol = 3))

## randomization probabilities are computed from the data of earlier
## participants
prev <- dat[1:19,]
res <- brar_binomial(y = sapply(0:2, function(k) sum(prev$y[prev$group == k])),
                     n = sapply(0:2, function(k) sum(prev$group == k)))
expect_equal(unname(prand[20,]), unname(res$prand))

## same seed gives same trial
set.seed(42)
expect_identical(sim_brar_binomial(n = 30, p = c(0.2, 0.4, 0.6), burnin = 9),
                 dat)

## pH0 = 1 gives equal randomization
dat1 <- sim_brar_binomial(n = 20, p = c(0.2, 0.4), pH0 = 1)
expect_equal(dat1$prand0, rep(0.5, 20))

## output of normal outcomes
set.seed(42)
dat <- sim_brar_normal(n = 30, mu = c(0, 1), sd = 2, burnin = 10)
expect_equal(names(dat), c("id", "group", "y", "prand0", "prand1", "note"))
expect_equal(dat$prand0 + dat$prand1, rep(1, 30))
expect_equal(dat$prand0[1:10], rep(0.5, 10))
expect_equal(attr(dat, "settings")$sd, 2)

## randomization probabilities are computed from a linear model of the data of
## earlier participants
prev <- dat[1:19,]
fit <- lm(y ~ factor(group), data = prev)
res <- brar_normal(estimate = unname(coef(fit)[2]),
                   sigma = unname(vcov(fit)[2,2, drop = FALSE]),
                   pm = 0, psigma = diag(1))
expect_equal(dat$prand1[20], unname(res$prand[2]))

## equal randomization with a note while effects cannot be estimated
dat <- sim_brar_normal(n = 3, mu = c(0, 1))
expect_equal(dat$prand0, rep(0.5, 3))
expect_false(anyNA(dat$note))
