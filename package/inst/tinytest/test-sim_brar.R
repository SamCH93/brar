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

## power transformation and capping
expect_error(sim_brar_binomial(n = 10, p = c(0.2, 0.4), power = -1))
expect_error(sim_brar_binomial(n = 10, p = c(0.2, 0.4), cap = c(0.6, 0.9)))
expect_error(sim_brar_normal(n = 10, mu = c(0, 1), cap = c(0.1, 0.4)))

## power = 0 gives equal randomization
dat <- sim_brar_binomial(n = 20, p = c(0.2, 0.8), power = 0)
expect_equal(dat$prand0, rep(0.5, 20))

## capping with 3 treatment groups: limits hold and ratios are kept
cap4 <- function(p) {
    brar:::modify_prand(prand = p, power = 1, cap = c(0.1, 0.9), i = 1, n = 10)
}
expect_equal(cap4(c(0.96, 0.02, 0.01, 0.01)), c(0.7, 0.1, 0.1, 0.1))
expect_equal(cap4(c(0.6, 0.29, 0.1, 0.01)), c(0.8*c(0.6, 0.29)/0.89, 0.1, 0.1))
expect_equal(cap4(c(0, 1, 0, 0)), c(0.1, 0.7, 0.1, 0.1))
expect_equal(cap4(c(0.4, 0.3, 0.2, 0.1)), c(0.4, 0.3, 0.2, 0.1))

## power transformation before capping, with exponent i/(2n)
expect_equal(brar:::modify_prand(prand = c(0.8, 0.2), power = "i/(2n)",
                                 cap = c(0, 1), i = 10, n = 10),
             sqrt(c(0.8, 0.2))/sum(sqrt(c(0.8, 0.2))))

## limits hold in trials with one treatment group
dat <- sim_brar_normal(n = 30, mu = c(0, 2), pH0 = 0, cap = c(0.2, 0.8))
expect_true(all(dat$prand1 >= 0.2 - 1e-12 & dat$prand1 <= 0.8 + 1e-12))
expect_equal(attr(dat, "settings")$cap, c(0.2, 0.8))

## block size must be a positive whole number
expect_error(sim_brar_binomial(n = 10, p = c(0.2, 0.4), block = 0))
expect_error(sim_brar_normal(n = 10, mu = c(0, 1), block = 2.5))

## probabilities stay the same within blocks after the burn-in, and are computed
## from the data before the block
set.seed(46)
dat <- sim_brar_binomial(n = 35, p = c(0.2, 0.6), burnin = 5, block = 10)
block <- rep(1:3, each = 10)
expect_equal(dat$prand1[1:5], rep(0.5, 5))
expect_true(all(tapply(dat$prand1[6:35], block, function(x) diff(range(x))) == 0))
for (start in c(6, 16, 26)) {
    prev <- dat[seq_len(start - 1),]
    res <- brar_binomial(y = sapply(0:1, function(k) sum(prev$y[prev$group == k])),
                         n = sapply(0:1, function(k) sum(prev$group == k)))
    expect_equal(dat$prand1[start], unname(res$prand[2]))
}

set.seed(47)
dat <- sim_brar_normal(n = 40, mu = c(0, 0.5, 0.2), burnin = 10, block = 15)
expect_true(all(tapply(dat$prand1[11:40], rep(1:2, each = 15),
                       function(x) diff(range(x))) == 0))
expect_equal(attr(dat, "settings")$block, 15)

## a failed computation at the start of a block applies to the whole block
dat <- sim_brar_normal(n = 12, mu = c(0, 0.5), block = 6)
expect_equal(dat$prand1[1:6], rep(0.5, 6))
expect_true(all(!is.na(dat$note[1:6])))
