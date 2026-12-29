library(tinytest)
library(brar)

## numbers reported in Pawel and Held (2026)

## fix the random number generator, as the example sequences depend on it
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion",
        sample.kind = "Rejection")

## reanalysis of the ECMO trial (exact method), 1 is survival, 0 is death
y <- c(1, 0, rep(1, 10))
treat <- c("ECMO", "control", rep("ECMO", 10))
ecmo <- function(pH0) {
    lapply(seq_along(y), function(i) {
        ind <- seq_len(i)
        brar_binomial(y = c(sum(y[ind][treat[ind] == "control"]),
                            sum(y[ind][treat[ind] == "ECMO"])),
                      n = c(sum(treat[ind] == "control"),
                            sum(treat[ind] == "ECMO")),
                      pH0 = pH0)
    })
}
## probability of the observed allocation sequence
prob_sequence <- function(pH0) {
    prand <- c(0.5, sapply(ecmo(pH0)[-12], function(res) res$prand[[2]]))
    prod(prand^(treat == "ECMO")*(1 - prand)^(treat == "control"))
}

## posterior probability that ECMO is effective at the end of the trial
expect_equal(round(ecmo(0)[[12]]$posterior[["H+1"]], 2), 0.99)
expect_equal(round(ecmo(0.5)[[12]]$posterior[["H+1"]], 2), 0.86)
## probability of the allocation sequence under equal randomization
expect_equal(round(100*prob_sequence(1), 3), 0.024)
## smallest Pr(H0) where the sequence is less likely than under the
## randomized play the winner rule (2.8%)
pH0seq <- seq(0, 1, 0.025)
below <- sapply(pH0seq, prob_sequence) < 1/36
expect_equal(pH0seq[which(below)[1]], 0.6)

## simulated example sequences with normal data (same seeds as in the paper)
simulate_seq <- function(n, mu, burnin, nburn, pm, psigma, pH0) {
    K <- length(mu) - 1
    groups <- factor(seq(0, K))
    group <- rep(groups, each = nburn)
    y <- rnorm(n = burnin, mean = rep(mu, each = nburn))
    for (i in seq(burnin + 1, n)) {
        fit <- lm(y ~ group)
        prand <- brar_normal(estimate = coef(fit)[-1],
                             sigma = vcov(fit)[-1,-1,drop = FALSE],
                             pm = pm, psigma = psigma, pH0 = pH0)$prand
        ## the paper draws from a binomial distribution in the two group case
        g <- if (K == 1) {
            rbinom(n = 1, size = 1, prob = prand[2]) + 1
        } else {
            sample(x = K + 1, size = 1, replace = TRUE, prob = prand)
        }
        group[i] <- groups[g]
        y[i] <- rnorm(n = 1, mean = mu[g])
    }
    data.frame(group, y)
}
## randomization probabilities for participant i computed from the data before
prand_at <- function(dat, i, pm, psigma, pH0) {
    fit <- lm(y ~ group, data = dat[seq_len(i - 1),])
    unname(brar_normal(estimate = coef(fit)[-1],
                       sigma = vcov(fit)[-1,-1,drop = FALSE],
                       pm = pm, psigma = psigma, pH0 = pH0)$prand)
}

## two groups: effect 0.25, 0, -0.25 (simulated one after the other)
set.seed(5)
mus <- list(c(0, 0.25), c(0, 0), c(0.25, 0))
dats <- lapply(mus, function(mu) {
    simulate_seq(n = 1000, mu = mu, burnin = 10, nburn = 5, pm = 0,
                 psigma = matrix(1), pH0 = 0)
})
expect_equal(sapply(dats, function(dat) sum(dat$group == 1)), c(922, 316, 92))
prand1 <- function(dat, pH0) prand_at(dat, 1000, 0, matrix(1), pH0)[2]
expect_equal(sapply(dats, prand1, pH0 = 0), c(0.993450, 0.070743, 0.013805),
             tolerance = 1e-4)
expect_equal(sapply(dats, prand1, pH0 = 0.5), c(0.849242, 0.428104, 0.229654),
             tolerance = 1e-4)

## three treatments and control
set.seed(12345)
psigma <- matrix(0.5, 3, 3) + diag(0.5, 3)
datmulti <- simulate_seq(n = 200, mu = c(0, 0.25, 0, -0.25), burnin = 8,
                         nburn = 2, pm = rep(0, 3), psigma = psigma, pH0 = 0)
expect_equal(prand_at(datmulti, 200, rep(0, 3), psigma, pH0 = 0),
             c(0.051794, 0.918067, 0.024560, 0.005578), tolerance = 1e-3)
expect_equal(prand_at(datmulti, 200, rep(0, 3), psigma, pH0 = 0.5),
             c(0.110992, 0.718538, 0.091892, 0.078579), tolerance = 1e-3)

## ## uncomment to compare the sequences with the figures in the paper
## pH0s <- seq(0, 1, 0.25)
## cols <- hcl.colors(n = length(pH0s), palette = "viridis")
## plot_seq <- function(dat, arm, burnin, pm, psigma, main) {
##     i <- seq(burnin + 1, nrow(dat))
##     prand <- sapply(pH0s, function(pH0) {
##         c(rep(1/nlevels(dat$group), burnin),
##           sapply(i, function(j) prand_at(dat, j, pm, psigma, pH0)[arm]))
##     })
##     matplot(prand, type = "s", lty = 1, col = cols, ylim = c(0, 1),
##             xlab = "Sample size", ylab = "Randomization probability",
##             main = main)
##     legend("topleft", legend = pH0s, col = cols, lty = 1, title = "Pr(H0)",
##            bty = "n", cex = 0.7)
## }
## ## main text: two groups
## par(mfrow = c(1, 3))
## for (k in 1:3) {
##     plot_seq(dats[[k]], arm = 2, burnin = 10, pm = 0, psigma = matrix(1),
##              main = paste("effect =", diff(mus[[k]])))
## }
## ## appendix: control and three treatments
## par(mfrow = c(2, 2))
## for (k in 1:4) {
##     plot_seq(datmulti, arm = k, burnin = 8, pm = rep(0, 3), psigma = psigma,
##              main = c("Control", paste("Treatment", 1:3))[k])
## }

## slow tests comparing operating characteristics with the simulation study
## results (10000 repetitions), run with "make test-simulation"
if (Sys.getenv("BRAR_SIMULATION_TESTS") == "true") {
    nsim <- 1000

    ## estimates should agree within 4 Monte Carlo standard errors
    expect_paper <- function(oc, measure, group, paper, papermcse) {
        x <- oc[oc$measure == measure & oc$group == group,]
        z <- (x$estimate - paper)/sqrt(x$mcse^2 + papermcse^2)
        expect_true(abs(z) < 4, info = paste(measure, "z =", round(z, 2)))
    }

    ## K = 1, pH0 = 0.5
    set.seed(1)
    oc <- oc_brar_binomial(nsim = nsim, n = 200, p = c(0.25, 0.45), pH0 = 0.5)
    expect_paper(oc, "mean outcome", "All", 0.403421, 0.000421)
    expect_paper(oc, "mean sample size", "Treatment 1", 153.600, 0.229)
    expect_paper(oc, "coverage", "Treatment 1", 0.8786, 0.00327)
    expect_paper(oc, "rejection rate", "Treatment 1", 0.8333, 0.00373)

    ## K = 3, Thompson sampling
    set.seed(2)
    oc <- oc_brar_binomial(nsim = nsim, n = 200, p = c(0.25, 0.45, 0.3, 0.3),
                           pH0 = 0)
    expect_paper(oc, "mean outcome", "All", 0.381200, 0.000462)
    expect_paper(oc, "mean sample size", "Treatment 1", 115.726, 0.366)
    expect_paper(oc, "coverage", "Treatment 1", 0.8290, 0.00377)
    expect_paper(oc, "rejection rate", "Treatment 1", 0.5721, 0.00495)

    ## repeated simulation of the normal examples with sim_brar_normal (burn-in
    ## allocations are random here but balanced in the paper)
    expect_mean <- function(x, paper, papermcse) {
        z <- (mean(x) - paper)/sqrt(var(x)/length(x) + papermcse^2)
        expect_true(abs(z) < 4, info = paste("z =", round(z, 2)))
    }

    ## K = 1, effect 0.25, randomization probability of participant 100
    prand100 <- function(pH0) {
        replicate(nsim, sim_brar_normal(n = 100, mu = c(-0.25, 0), pH0 = pH0,
                                        psigma = matrix(1),
                                        burnin = 4)$prand1[100])
    }
    set.seed(3)
    expect_mean(prand100(0), 0.790814, 0.002377)
    expect_mean(prand100(0.5), 0.658222, 0.001577)

    ## K = 3, prior correlation 0.5, participants 50 and 100
    set.seed(4)
    prand <- replicate(nsim, sim_brar_normal(n = 100,
                                             mu = c(0, 0.25, 0, -0.25),
                                             burnin = 8)$prand1[c(50, 100)])
    expect_mean(prand[1,], 0.358816, 0.001817)
    expect_mean(prand[2,], 0.406668, 0.002152)
}
