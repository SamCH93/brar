#' @title Operating characteristics of Bayesian response-adaptive randomization
#'     for binary outcomes
#'
#' @description This function estimates operating characteristics of a trial
#'     design with binary outcomes by repeatedly simulating trials with
#'     \code{\link{sim_brar_binomial}}.
#'
#' @param nsim Number of simulated trials
#' @param ... Arguments passed to \code{\link{sim_brar_binomial}} (at least
#'     \code{n} and \code{p})
#' @param level Confidence level of the confidence intervals in the final
#'     analysis. Defaults to \code{0.95}
#' @param progress Whether to show a progress bar. Defaults to \code{TRUE} in
#'     interactive sessions and \code{FALSE} otherwise
#' @param keep_results Whether to also return the results of the individual
#'     trials. If \code{TRUE}, they are stored in the attribute \code{"results"},
#'     a data frame with one row per trial containing the mean outcome, fallback
#'     rate, group sizes, effect estimates, and confidence limits. Defaults to
#'     \code{FALSE}
#' @param method Method for the final analysis. Either \code{"wald"} (default),
#'     or \code{"wilson"}. See details
#'
#' @details Each treatment is compared with control in terms of the difference
#'     in success probabilities. The \code{method} argument determines how its
#'     confidence interval is computed:
#'     \describe{
#'       \item{\code{"wald"}}{Wald confidence interval.}
#'       \item{\code{"wilson"}}{Newcombe's hybrid score interval, which combines
#'         the Wilson intervals of the two groups.}
#'     }
#'     The rejection rate is the proportion of trials where the lower confidence
#'     limit is above zero. It estimates the type I error rate if the true
#'     difference is zero, and the power if it is positive. Neither method
#'     accounts for the response-adaptive randomization. Trials where a group
#'     has no participants are excluded from the summaries of the affected
#'     treatments.
#'
#' @return A data frame with one row per operating characteristic and group,
#'     with its estimate, Monte Carlo standard error (\code{mcse}), and the
#'     number of trials used (\code{nsim}). The equal randomization fallback
#'     rate is the proportion of participants who were allocated with equal
#'     randomization because the randomization probabilities could not be
#'     computed (burn-in not included). The simulation and analysis settings are
#'     stored in the attribute \code{"settings"}.
#'
#' @author Samuel Pawel
#'
#' @seealso \code{\link{sim_brar_binomial}}
#'
#' @examples
#' set.seed(44)
#' oc_brar_binomial(nsim = 5, n = 100, p = c(0.25, 0.45, 0.35),
#'                  method = "wilson")
#'
#' @export
oc_brar_binomial <- function(nsim, ..., level = 0.95, progress = interactive(),
                             keep_results = FALSE,
                             method = c("wald", "wilson")) {
    method <- match.arg(method)
    stopifnot(
        length(nsim) == 1, is.numeric(nsim), is.finite(nsim), nsim >= 2,
        length(level) == 1, is.numeric(level), 0 < level, level < 1
    )

    results <- oc_simulate(nsim = nsim, progress = progress, trial = function(i) {
        dat <- sim_brar_binomial(...)
        theta <- attr(dat, "settings")$p
        ng <- tabulate(dat$group + 1L, nbins = length(theta))
        sg <- vapply(X = seq_along(theta), FUN = function(g) {
            sum(dat$y[dat$group == g - 1])
        }, FUN.VALUE = numeric(1))
        ## analyze each treatment versus control
        effects <- vapply(X = seq_along(theta)[-1], FUN = function(g) {
            probdiff(s = sg[c(1, g)], n = ng[c(1, g)], level = level,
                     method = method)
        }, FUN.VALUE = numeric(3))
        list(settings = attr(dat, "settings"), theta = theta, ng = ng,
             meany = mean(dat$y),
             fallback = mean(!is.na(dat$note)),
             est = effects[1,], lower = effects[2,], upper = effects[3,])
    })

    oc_summary(results, list(nsim = nsim, level = level, method = method),
               keep_results = keep_results)
}


#' @title Operating characteristics of Bayesian response-adaptive randomization
#'     for normal outcomes
#'
#' @description This function estimates operating characteristics of a trial
#'     design with normal outcomes by repeatedly simulating trials with
#'     \code{\link{sim_brar_normal}}.
#'
#' @inheritParams oc_brar_binomial
#' @param ... Arguments passed to \code{\link{sim_brar_normal}} (at least
#'     \code{n} and \code{mu})
#'
#' @details Each treatment is compared with control using the mean difference
#'     and its t confidence interval from a linear model with common variance.
#'     The rejection rate is the proportion of trials where the lower confidence
#'     limit is above zero. It estimates the type I error rate if the true mean
#'     difference is zero, and the power if it is positive. Trials where the
#'     mean differences cannot be estimated are excluded from the effect
#'     summaries.
#'
#' @inherit oc_brar_binomial return
#'
#' @author Samuel Pawel
#'
#' @seealso \code{\link{sim_brar_normal}}
#'
#' @examples
#' set.seed(45)
#' oc_brar_normal(nsim = 5, n = 50, mu = c(0, 0.3, 0.5))
#'
#' @export
oc_brar_normal <- function(nsim, ..., level = 0.95,
                           progress = interactive(),
                           keep_results = FALSE) {
    stopifnot(
        length(nsim) == 1, is.numeric(nsim), is.finite(nsim), nsim >= 2,
        length(level) == 1, is.numeric(level), 0 < level, level < 1
    )

    results <- oc_simulate(nsim = nsim, progress = progress, trial = function(i) {
        dat <- sim_brar_normal(...)
        theta <- attr(dat, "settings")$mu
        ng <- tabulate(dat$group + 1L, nbins = length(theta))
        ## mean differences with t confidence intervals
        est <- lower <- upper <- rep(NA_real_, length(theta) - 1)
        if (all(ng > 0) && nrow(dat) > length(theta)) {
            fit <- stats::lm(y ~ factor(group), data = dat)
            est <- unname(stats::coef(fit)[-1])
            ci <- stats::confint(fit, level = level)[-1,,drop = FALSE]
            lower <- unname(ci[,1])
            upper <- unname(ci[,2])
        }
        list(settings = attr(dat, "settings"), theta = theta, ng = ng,
             meany = mean(dat$y),
             fallback = mean(!is.na(dat$note)),
             est = est, lower = lower, upper = upper)
    })

    oc_summary(results, list(nsim = nsim, level = level),
               keep_results = keep_results)
}


## internal function to analyze one treatment versus control
## s, n: number of successes and participants (control first)
probdiff <- function(s, n, level, method) {
    res <- c(est = NA_real_, lower = NA_real_, upper = NA_real_)
    if (any(n == 0)) return(res)
    p <- s/n
    est <- p[2] - p[1]
    res["est"] <- est

    if (method == "wald") {
        half <- stats::qnorm(p = (1 + level)/2)*sqrt(sum(p*(1 - p)/n))
        res[c("lower", "upper")] <- est + c(-half, half)
    } else {
        ## Wilson intervals of the two proportions (one column per group)
        ci <- sapply(X = 1:2, FUN = function(g) {
            suppressWarnings(stats::prop.test(x = s[g], n = n[g],
                                              conf.level = level,
                                              correct = FALSE))$conf.int
        })
        l <- ci[1,]
        u <- ci[2,]
        ## combine into interval for the difference with square-and-add approach
        res["lower"] <- est - sqrt((p[2] - l[2])^2 + (u[1] - p[1])^2)
        res["upper"] <- est + sqrt((u[2] - p[2])^2 + (p[1] - l[1])^2)
    }
    return(res)
}


## internal function to simulate the trials, optionally with a progress bar
oc_simulate <- function(nsim, trial, progress) {
    stopifnot(isTRUE(progress) || isFALSE(progress))
    if (progress) {
        pb <- utils::txtProgressBar(min = 0, max = nsim, style = 3)
        on.exit(close(pb))
    }
    lapply(X = seq_len(nsim), FUN = function(i) {
        res <- trial(i)
        if (progress) utils::setTxtProgressBar(pb, i)
        res
    })
}


## internal function to summarize the results of the simulated trials
oc_summary <- function(results, settings, keep_results) {
    stopifnot(isTRUE(keep_results) || isFALSE(keep_results))
    theta <- results[[1]]$theta
    groups <- c("Control", paste("Treatment", seq_len(length(theta) - 1)))

    ## extract an element from all trials (one row per trial)
    extract <- function(name) {
        do.call("rbind", lapply(X = results, FUN = `[[`, name))
    }
    ## estimate and Monte Carlo standard error of a mean, or of a proportion
    ## (binomial standard error) for logical values
    summarize <- function(x, measure, group) {
        x <- x[!is.na(x)]
        est <- mean(x)
        mcse <- if (is.logical(x)) {
            sqrt(est*(1 - est)/length(x))
        } else {
            stats::sd(x)/sqrt(length(x))
        }
        data.frame(measure = measure, group = group, estimate = est,
                   mcse = mcse, nsim = length(x))
    }

    ng <- extract("ng")
    est <- extract("est")
    lower <- extract("lower")
    upper <- extract("upper")

    overall <- summarize(extract("meany"), "mean outcome", "All")
    fallback <- summarize(extract("fallback"), "equal rand. fallback rate", "All")
    size <- lapply(X = seq_along(groups), FUN = function(g) {
        summarize(ng[,g], "mean sample size", groups[g])
    })
    ## one block of rows per measure, with one row per treatment
    K <- length(theta) - 1
    truth <- theta[-1] - theta[1]
    bytreatment <- function(measure, x) {
        lapply(X = seq_len(K), FUN = function(k) {
            summarize(x(k), measure, groups[k + 1])
        })
    }
    bias <- bytreatment("bias", function(k) est[,k] - truth[k])
    coverage <- bytreatment("coverage", function(k) {
        lower[,k] < truth[k] & upper[,k] > truth[k]
    })
    rejection <- bytreatment("rejection rate", function(k) lower[,k] > 0)

    out <- do.call("rbind", c(list(overall), size, bias, coverage, rejection,
                              list(fallback)))
    attr(out, "settings") <- c(results[[1]]$settings, settings)
    if (keep_results) {
        colnames(ng) <- paste0("n", seq(0, K))
        colnames(est) <- paste0("est", seq_len(K))
        colnames(lower) <- paste0("lower", seq_len(K))
        colnames(upper) <- paste0("upper", seq_len(K))
        attr(out, "results") <- data.frame(mean_outcome = c(extract("meany")),
                                           fallback = c(extract("fallback")),
                                           ng, est, lower, upper)
    }
    return(out)
}
