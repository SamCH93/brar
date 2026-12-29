#' @title Simulate a trial with Bayesian response-adaptive randomization for
#'     binary outcomes
#'
#' @description This function simulates one trial with binary outcomes, a
#'     control group, and one or more treatment groups. Participants are
#'     allocated with Bayesian response-adaptive randomization. Before each
#'     participant (or block of participants), the randomization probabilities
#'     are computed with \code{\link{brar_binomial}} from the data observed so
#'     far. Optionally, the trial can start with a burn-in phase with equal
#'     randomization. Binary outcomes are coded as \code{1} for success and
#'     \code{0} for failure.
#'
#' @inheritParams brar_binomial
#' @param n Total number of participants
#' @param p Vector of true success probabilities. The first element corresponds
#'     to the control group, and the remaining elements correspond to the
#'     treatment groups
#' @param burnin Number of participants at the start of the trial that are
#'     allocated with equal randomization. Defaults to \code{0}
#' @param block Block size. The randomization probabilities are computed at the
#'     start of each block after the burn-in and then stay the same for the next
#'     \code{block} participants, who are still randomized independently of each
#'     other. Defaults to \code{1} (update before every participant)
#' @param power Exponent of the power transformation of the randomization
#'     probabilities. The probabilities are raised to this power and then
#'     normalized to sum to one, that is, \eqn{p_j}{p_j} is replaced by
#'     \eqn{p_j^c / \sum_l p_l^c}{p_j^c / sum_l p_l^c} with exponent
#'     \eqn{c}{c}. Values below one move them toward equal
#'     randomization. Either a non-negative number or \code{"i/(2n)"} (exponent
#'     increasing with participant \code{i} out of \code{n}, where \code{i} is
#'     the first participant of the block). Defaults to \code{1} (no
#'     transformation)
#' @param cap Lower and upper limit of the randomization probabilities.
#'     Probabilities outside the limits are set to the limit, and the remaining
#'     probabilities are rescaled so that all sum to one, keeping their ratios.
#'     Specifically, the capped probabilities are \code{pmin(pmax(a*p, cap[1]),
#'     cap[2])} with the factor \code{a} chosen such that they sum to one.
#'     Capping is applied after the power transformation. Defaults to \code{c(0,
#'     1)} (no capping)
#'
#' @return A data frame with one row per participant and the columns
#'     \describe{
#'       \item{\code{id}}{Participant index.}
#'       \item{\code{group}}{Allocated group (\code{0} is control, \code{k} is
#'         treatment \code{k}).}
#'       \item{\code{y}}{Simulated outcome.}
#'       \item{\code{prand0}, \code{prand1}, ...}{Randomization probabilities
#'         used to allocate the participant.}
#'       \item{\code{note}}{\code{NA}, or a note if equal randomization was
#'         used because the randomization probabilities could not be
#'         computed.}
#'     }
#'     The simulation settings are stored in the attribute \code{"settings"}.
#'
#' @author Samuel Pawel
#'
#' @seealso \code{\link{oc_brar_binomial}}, \code{\link{brar_binomial}}
#'
#' @examples
#' ## 1 control and 2 treatment groups
#' set.seed(4243)
#' dat <- sim_brar_binomial(n = 60, p = c(0.25, 0.45, 0.3), pH0 = 0.5, burnin = 5)
#' head(dat)
#' table(dat$group)
#' plot(dat$id, dat$prand1, type = "s", ylim = c(0, 1),
#'      xlab = "Participant", ylab = "Randomization probability treatment 1")
#'
#' @export
sim_brar_binomial <- function(n, p, pH0 = 0.5, a0 = 1, b0 = 1,
                              a = rep(1, length(p)), b = rep(1, length(p)),
                              burnin = 0, block = 1, power = 1,
                              cap = c(0, 1)) {

    ## input checks
    stopifnot(
        length(n) == 1,
        is.numeric(n),
        is.finite(n),
        n >= 1,
        n == round(n),

        is.numeric(p),
        length(p) >= 2,
        all(is.finite(p)),
        all(p >= 0), all(p <= 1),

        length(pH0) == 1,
        is.numeric(pH0),
        is.finite(pH0),
        0 <= pH0, pH0 <= 1,

        length(a0) == 1, is.numeric(a0), is.finite(a0), a0 > 0,
        length(b0) == 1, is.numeric(b0), is.finite(b0), b0 > 0,
        length(a) == length(p), is.numeric(a), all(is.finite(a)), all(a > 0),
        length(b) == length(p), is.numeric(b), all(is.finite(b)), all(b > 0),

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
        0 <= cap[1], cap[1] <= 1/length(p),
        1/length(p) <= cap[2], cap[2] <= 1
    )

    ngroups <- length(p)
    group <- integer(n)
    y <- integer(n)
    prand <- matrix(NA_real_, nrow = n, ncol = ngroups)
    colnames(prand) <- paste0("prand", seq(0, ngroups - 1))
    note <- rep(NA_character_, n)
    ## randomization probabilities of the current block and their note
    prandi <- rep(1/ngroups, ngroups)
    notei <- NA_character_
    ncur <- rep(0, ngroups) # current number of participants per group
    ycur <- rep(0, ngroups) # current number of successes per group

    for (i in seq_len(n)) {
        ## update the probabilities at the start of each block after burn-in:
        ## i - burnin - 1 participants came between burn-in and participant i,
        ## so the remainder is zero for the first participant of each block
        ## (otherwise prandi is kept from the previous participant)
        if (i > burnin && pH0 < 1 && (i - burnin - 1) %% block == 0) {
            prandi <- rep(1/ngroups, ngroups)
            notei <- NA_character_
            res <- tryCatch(brar_binomial(y = ycur, n = ncur, a0 = a0, b0 = b0,
                                          a = a, b = b, pH0 = pH0),
                            error = function(e) NULL)
            if (is.null(res) || any(!is.finite(res$prand))) {
                notei <- "equal randomization due to computational problems"
            } else {
                prandi <- modify_prand(prand = unname(res$prand), power = power,
                                       cap = cap, i = i, n = n)
            }
        }
        prand[i,] <- prandi
        note[i] <- notei

        ## allocate participant and simulate outcome
        g <- sample.int(n = ngroups, size = 1, prob = prandi)
        yi <- stats::rbinom(n = 1, size = 1, prob = p[g])
        group[i] <- g - 1L
        y[i] <- yi
        ncur[g] <- ncur[g] + 1
        ycur[g] <- ycur[g] + yi
    }

    dat <- data.frame(id = seq_len(n), group = group, y = y, prand,
                      note = note)
    attr(dat, "settings") <- list(outcome = "binomial", n = n, p = p, pH0 = pH0,
                                  a0 = a0, b0 = b0, a = a, b = b,
                                  burnin = burnin, block = block, power = power,
                                  cap = cap)
    return(dat)
}
