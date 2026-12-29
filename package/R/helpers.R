## internal function to cap randomization probabilities: find the factor a such
## that the values of a*prand, truncated to [lo, hi], sum to one. The sum is
## piecewise linear in a, so the solution is obtained by linear interpolation
cap_prand <- function(prand, lo, hi) {
    total <- function(a) sum(pmin(pmax(a*prand, lo), hi))
    ## factors at which a group reaches the lower or upper limit
    a <- c(0, lo/prand, hi/prand)
    a <- sort(a[is.finite(a)])
    s <- vapply(X = a, FUN = total, FUN.VALUE = numeric(1))
    j <- which(s >= 1 - 1e-12)[1] # first point where the sum reaches one
    a1 <- if (j > 1) {
        a[j-1] + (1 - s[j-1])/(s[j] - s[j-1])*(a[j] - a[j-1])
    } else a[1]
    return(pmin(pmax(a1*prand, lo), hi))
}

## internal function to modify randomization probabilities with a power
## transformation followed by capping
## power: number, or "i/(2n)" for participant i out of n
modify_prand <- function(prand, power, cap, i, n) {
    if (identical(power, "i/(2n)")) power <- i/(2*n)
    if (power != 1) {
        prand <- prand^power/sum(prand^power)
    }
    if (cap[1] > 0 || cap[2] < 1) {
        prand <- cap_prand(prand, lo = cap[1], hi = cap[2])
    }
    return(prand)
}

#' Print method for class \code{"brar"}
#' @method print brar
#'
#' @param x Object of class \code{"brar"}
#' @param digits Number of digits for formatting of numbers
#' @param ... Other arguments (for consistency with the generic)
#'
#' @return Prints text summary in the console and invisibly returns the
#'     \code{"brar"} object
#'
#' @author Samuel Pawel
#'
#' @examples
#' brar_binomial(y1 = 20, y2 = 30, n1 = 50, n2 = 50, pH0 = 0.5)
#'
#' @noRd
#' @export
print.brar <- function(x, digits = 3, ...) {

    cat("DATA\n")
    print(x$dat, digits = digits, row.names = FALSE)
    cat("\n")

    cat("PRIOR PROBABILITIES\n")
    print(x$prior, digits = digits, row.names = FALSE)
    cat("\n")

    cat("BAYES FACTORS (BF_ij)\n")
    print(x$BF_ij, digits = digits, row.names = FALSE)
    cat("\n")

    cat("POSTERIOR PROBABILITIES\n")
    print(x$post, digits = digits, row.names = FALSE)
    cat("\n")

    cat("RANDOMIZATION PROBABILITIES\n")
    print(x$prand, digits = digits, row.names = FALSE)
    cat("\n")

    invisible(x)
}


## #' Plot method for class \code{"brar"}
## #' @method plot brar
## #'
## #' @param x Object of class \code{"brar"}
## #' @param ... Other arguments (for consistency with the generic)
## #'
## #' @return Plots
## #'
## #' @author Samuel Pawel
## #'
## #' @seealso \code{\link{brar}}
## #'
## #' @export
## plot.brar <- function(x, ...) {

## }
