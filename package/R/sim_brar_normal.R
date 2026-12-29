#' @title Simulate a trial with Bayesian response-adaptive randomization for
#'     normal outcomes
#'
#' @description This function simulates one trial with normally distributed
#'     outcomes, a control group, and one or more treatment groups. Participants
#'     are allocated with Bayesian response-adaptive randomization. Before each
#'     participant (or block of participants), the mean differences between
#'     treatments and control are estimated with a linear model from the data
#'     observed so far, and the randomization probabilities are computed with
#'     \code{\link{brar_normal}}. Optionally, the trial can start with a burn-in
#'     phase with equal randomization. Equal randomization is also used until
#'     every group has an observation and the residual variance can be
#'     estimated. By default, the normal prior for the mean differences has
#'     means of zero, variances of one, and correlations of 0.5.
#'
#' @inheritParams brar_normal
#' @inheritParams sim_brar_binomial
#' @param mu Vector of true means. The first element corresponds to the control
#'     group, and the remaining elements correspond to the treatment groups
#' @param sd True standard deviation of the outcome, common to all groups.
#'     Defaults to \code{1}
#'
#' @inherit sim_brar_binomial return
#'
#' @author Samuel Pawel
#'
#' @seealso \code{\link{oc_brar_normal}}, \code{\link{brar_normal}}
#'
#' @examples
#' ## 1 control and 2 treatment groups
#' set.seed(43)
#' dat <- sim_brar_normal(n = 60, mu = c(0, 0.5, 0.2), burnin = 10)
#' head(dat, n = 15)
#' table(dat$group)
#' plot(dat$id, dat$prand1, type = "s", ylim = c(0, 1),
#'      xlab = "Participant", ylab = "Randomization probability treatment 1")
#'
#' @export
sim_brar_normal <- function(n, mu, sd = 1, pH0 = 0.5,
                            pm = rep(0, length(mu) - 1),
                            psigma = 0.5*diag(length(mu) - 1) +
                                matrix(0.5, length(mu) - 1, length(mu) - 1),
                            burnin = 0, block = 1, power = 1,
                            cap = c(0, 1)) {

    ## input checks
    stopifnot(
        length(n) == 1,
        is.numeric(n),
        is.finite(n),
        n >= 1,
        n == round(n),

        is.numeric(mu),
        length(mu) >= 2,
        all(is.finite(mu)),

        length(sd) == 1,
        is.numeric(sd),
        is.finite(sd),
        sd > 0,

        length(pH0) == 1,
        is.numeric(pH0),
        is.finite(pH0),
        0 <= pH0, pH0 <= 1,

        length(pm) == length(mu) - 1,
        is.numeric(pm),
        all(is.finite(pm)),

        is.matrix(psigma),
        is.numeric(psigma),
        nrow(psigma) == length(mu) - 1,
        ncol(psigma) == length(mu) - 1,
        all(is.finite(psigma)),

        length(burnin) == 1,
        is.numeric(burnin),
        is.finite(burnin),
        burnin >= 0,

        length(block) == 1,
        is.numeric(block),
        is.finite(block),
        block >= 1,
        block == round(block),

        length(power) == 1,
        identical(power, "i/(2n)") ||
            (is.numeric(power) && is.finite(power) && power >= 0),

        length(cap) == 2,
        is.numeric(cap),
        all(is.finite(cap)),
        0 <= cap[1], cap[1] <= 1/length(mu),
        1/length(mu) <= cap[2], cap[2] <= 1
    )

    ngroups <- length(mu)
    group <- integer(n)
    y <- numeric(n)
    prand <- matrix(NA_real_, nrow = n, ncol = ngroups)
    colnames(prand) <- paste0("prand", seq(0, ngroups - 1))
    note <- rep(NA_character_, n)
    ## randomization probabilities of the current block and their note
    prandi <- rep(1/ngroups, ngroups)
    notei <- NA_character_

    for (i in seq_len(n)) {
        ## update the probabilities at the start of each block after burn-in:
        ## i - burnin - 1 participants came between burn-in and participant i,
        ## so the remainder is zero for the first participant of each block
        ## (otherwise prandi is kept from the previous participant)
        if (i > burnin && pH0 < 1 && (i - burnin - 1) %% block == 0) {
            prandi <- rep(1/ngroups, ngroups)
            notei <- NA_character_
            prev <- seq_len(i - 1)
            res <- NULL
            ## all groups observed and at least one residual degree of freedom
            if (i - 1 > ngroups && all(seq(0, ngroups - 1) %in% group[prev])) {
                res <- tryCatch({
                    fit <- stats::lm(y[prev] ~ factor(group[prev]))
                    brar_normal(estimate = unname(stats::coef(fit)[-1]),
                                sigma = unname(stats::vcov(fit)[-1,-1,drop = FALSE]),
                                pm = pm, psigma = psigma, pH0 = pH0)
                }, error = function(e) NULL)
            }
            if (is.null(res) || any(!is.finite(res$prand))) {
                notei <- "equal randomization as effects could not be estimated"
            } else {
                prandi <- modify_prand(prand = unname(res$prand), power = power,
                                       cap = cap, i = i, n = n)
            }
        }
        prand[i,] <- prandi
        note[i] <- notei

        ## allocate participant and simulate outcome
        g <- sample.int(n = ngroups, size = 1, prob = prandi)
        group[i] <- g - 1L
        y[i] <- stats::rnorm(n = 1, mean = mu[g], sd = sd)
    }

    dat <- data.frame(id = seq_len(n), group = group, y = y, prand,
                      note = note)
    attr(dat, "settings") <- list(outcome = "normal", n = n, mu = mu, sd = sd,
                                  pH0 = pH0, pm = pm, psigma = psigma,
                                  burnin = burnin, block = block, power = power,
                                  cap = cap)
    return(dat)
}
