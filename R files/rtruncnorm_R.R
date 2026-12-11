################################################################################
# rtruncnorm_R.R
#
# Plain-R copy of truncnorm::rtruncnorm (truncnorm package, Mersmann et al.), used only when the
# truncnorm package cannot be loaded (for example when Windows Application Control blocks its DLL).
# It follows the package's C code step by step (same sampling algorithm and the same order of calls
# to the random number generator), so with the same seed it gives the same numbers.
# f.rtruncnorm() uses the package when it is available and this copy otherwise.
################################################################################
.tn.t1 <- 0.15; .tn.t2 <- 2.18; .tn.t3 <- 0.725; .tn.t4 <- 0.45

.tn.ers_a_inf <- function(a) { repeat { x <- rexp(1, rate = a) + a; rho <- exp(-0.5 * (x - a)^2); if (!(runif(1) > rho)) return(x) } }
.tn.ers_a_b <- function(a, b) { repeat { x <- rexp(1, rate = a) + a; rho <- exp(-0.5 * (x - a)^2); if (!(runif(1) > rho || x > b)) return(x) } }
.tn.nrs_a_b <- function(a, b) { x <- -.Machine$double.xmax; while (x < a || x > b) x <- rnorm(1); x }
.tn.nrs_a_inf <- function(a) { x <- -.Machine$double.xmax; while (x < a) x <- rnorm(1); x }
.tn.hnrs_a_b <- function(a, b) { x <- a - 1; while (x < a || x > b) x <- abs(rnorm(1)); x }
.tn.urs_a_b <- function(a, b) {
  ub <- if (a < 0 && b > 0) 1 / sqrt(2 * pi) else dnorm(a)
  repeat { x <- runif(1, a, b); if (!(runif(1) * ub > dnorm(x))) return(x) }
}
.tn.left <- function(a, mean, sd) { alpha <- (a - mean) / sd
  if (alpha < .tn.t4) mean + sd * .tn.nrs_a_inf(alpha) else mean + sd * .tn.ers_a_inf(alpha) }
.tn.right <- function(b, mean, sd) { beta <- (b - mean) / sd; mean - sd * .tn.left(-beta, 0, 1) }
.tn.ab <- function(a, b, mean, sd) {
  alpha <- (a - mean) / sd; beta <- (b - mean) / sd
  phi_a <- dnorm(alpha); phi_b <- dnorm(beta)
  if (beta <= alpha) return(NA_real_)
  if (alpha <= 0 && 0 <= beta) {
    if (phi_a <= .tn.t1 || phi_b <= .tn.t1) mean + sd * .tn.nrs_a_b(alpha, beta) else mean + sd * .tn.urs_a_b(alpha, beta)
  } else if (alpha > 0) {
    if (phi_a / phi_b <= .tn.t2) mean + sd * .tn.urs_a_b(alpha, beta)
    else if (alpha < .tn.t3) mean + sd * .tn.hnrs_a_b(alpha, beta)
    else mean + sd * .tn.ers_a_b(alpha, beta)
  } else {
    if (phi_b / phi_a <= .tn.t2) mean - sd * .tn.urs_a_b(-beta, -alpha)
    else if (beta > -.tn.t3) mean - sd * .tn.hnrs_a_b(-beta, -alpha)
    else mean - sd * .tn.ers_a_b(-beta, -alpha)
  }
}
rtruncnorm_R <- function(n, a = -Inf, b = Inf, mean = 0, sd = 1) {
  if (length(n) > 1) n <- length(n)
  n <- as.integer(n); if (n == 0) return(numeric(0))
  out <- numeric(n)
  for (i in seq_len(n)) {
    ca <- a[(i - 1) %% length(a) + 1]; cb <- b[(i - 1) %% length(b) + 1]
    cm <- mean[(i - 1) %% length(mean) + 1]; cs <- sd[(i - 1) %% length(sd) + 1]
    out[i] <- if (is.finite(ca) && is.finite(cb)) .tn.ab(ca, cb, cm, cs)
              else if (ca == -Inf && is.finite(cb)) .tn.right(cb, cm, cs)
              else if (is.finite(ca) && cb == Inf) .tn.left(ca, cm, cs)
              else if (ca == -Inf && cb == Inf) rnorm(1, cm, cs)
              else NA_real_
  }
  out
}
.tn.pkg <- suppressWarnings(tryCatch(requireNamespace("truncnorm", quietly = TRUE), error = function(e) FALSE))
f.rtruncnorm <- if (isTRUE(.tn.pkg)) truncnorm::rtruncnorm else rtruncnorm_R
