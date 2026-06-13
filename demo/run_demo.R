#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# SkewTIOT demo: simulate a small joint longitudinal / informative-observation
# -time data set and fit the Monte-Carlo ECM estimator.
#
# Run from the package root after installing SkewTIOT:
#     Rscript demo/run_demo.R
#
# Everything below is self-contained; no external data are required.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(SkewTIOT)
  library(mvtnorm)   # rmvnorm() for the data-generating process
})

set.seed(20260613)

## ---- True parameter values ------------------------------------------------
## Two correlated longitudinal outcomes (K = 2); one subject-level covariate Z
## drives both the longitudinal mean and the visit intensity (informative
## observation times). The shared skew-t random effect b couples the two
## processes through the loading eta.
beta  <- matrix(c(1, 1, 1, 1), nrow = 2)          # 2 outcomes x 2 covariates (X1, Z)
Sige  <- matrix(c(1, 0.3, 0.3, 1), 2, 2) / 5      # residual covariance
eta   <- c(0.1, -0.1)                             # frailty -> visit-intensity loading
gamma <- 0.4                                      # Z effect on visit intensity
Gam   <- matrix(c(1, 0.2, 0.2, 1), 2, 2)          # random-effect scale matrix
Del   <- c(0.2, -0.2)                             # skewness (location) parameter
nu    <- 10                                       # skew-t degrees of freedom
tau   <- 1                                        # end of follow-up
n     <- 200                                      # number of subjects

## ---- Data-generating helpers ----------------------------------------------
# Thinning generator for a non-homogeneous Poisson visit process.
NonHPP_gen <- function(lambdat, censor, lambda.bar) {
  nn <- rpois(1, censor * lambda.bar)
  if (nn == 0) return(numeric(0))
  tt <- sort(runif(nn, 0, censor))
  tt[(lambdat(tt) / lambda.bar) > runif(nn)]
}

# One subject: draw the skew-t random effect, its informative visit times, and
# the longitudinal outcomes observed at those times.
sim_one <- function(id) {
  Z <- runif(1, 0, 2)
  V <- rgamma(1, shape = nu / 2, scale = 2 / nu)
  U <- rnorm(1)
  c_nu <- -sqrt(nu / pi) * gamma((nu - 1) / 2) / gamma(nu / 2)   # E[|U|/sqrt(V)] centering
  b <- as.vector(rmvnorm(1, mean = abs(U) * Del, sigma = Gam) / sqrt(V)) + c_nu * Del

  obs_rate <- exp(gamma * Z + sum(eta * b))
  obs_fun  <- function(tt) 5 * exp(-tt / 10) * obs_rate
  times <- NonHPP_gen(obs_fun, tau, 10 * obs_rate)
  times <- times[times > 0 & times < tau]
  m <- length(times)
  if (m == 0) return(NULL)

  X1 <- rnorm(m, 0, 0.1)
  Xmat <- cbind(X1 = X1, Z = Z)
  err  <- rmvnorm(m, sigma = Sige)
  Y    <- t(t(Xmat %*% t(beta) + err) + b)
  colnames(Y) <- c("Y1", "Y2")

  data.frame(STUDY_ID = id, Time = times, Y, Xmat, censor = tau)
}

cat(sprintf("Simulating %d subjects ...\n", n))
df <- do.call(rbind, lapply(seq_len(n), sim_one))
cat(sprintf("  %d subjects, %d total observations (mean %.1f visits/subject)\n",
            length(unique(df$STUDY_ID)), nrow(df), nrow(df) / length(unique(df$STUDY_ID))))

## ---- Assemble the input-shape contract ------------------------------------
## Y: all_n x K outcomes; X: all_n x p_X covariates (no intercept column here,
## so ifintercetp = FALSE); Z: one row PER SUBJECT; censor: one value per subject.
Y_all <- as.matrix(df[, c("Y1", "Y2")])
X_all <- as.matrix(df[, c("X1", "Z")])
first <- !duplicated(df$STUDY_ID)
Z_all <- as.matrix(df[first, "Z", drop = FALSE])
cens  <- df$censor[first]

## ---- Fit ------------------------------------------------------------------
## stiot_fnu_est_only runs the MCEM at fixed nu and returns point estimates --
## the fast path used by the simulation study. ifpar = FALSE keeps the demo
## single-core and portable; set ifpar = TRUE (optionally paracl = <cluster>)
## to parallelize the per-subject E-step on larger problems.
cat("\nFitting (about a minute single-core) ...\n")
fit <- stiot_fnu_est_only(
  ID = df$STUDY_ID, Y = Y_all, X = X_all, Z = Z_all, Time = df$Time,
  censor = cens, nbatch = 2000, nu_value = nu,
  ifpar = FALSE, ifintercetp = FALSE, verbose = 1
)

## For profile-likelihood standard errors, z-scores, observed log-likelihood,
## AIC and BIC, swap in stiot_fnu_est() (same arguments). It adds a numerical-
## Jacobian variance step, so it is several times slower than the call above:
##
##   fit <- stiot_fnu_est(
##     ID = df$STUDY_ID, Y = Y_all, X = X_all, Z = Z_all, Time = df$Time,
##     censor = cens, nbatch = 2000, nu_value = nu,
##     ifpar = TRUE, ifintercetp = FALSE, verbose = 1)
##   fit$SE; fit$zres; fit$AIC; fit$BIC

## ---- Report ---------------------------------------------------------------
cat("\n================ Estimates (truth in parentheses) ================\n")
cat("beta (longitudinal mean, rows = outcomes, cols = [X1, Z]):\n")
print(round(fit$beta, 3))
cat(sprintf("\neta  (frailty loading): %s   (true %s)\n",
            paste(round(fit$eta, 3), collapse = ", "),
            paste(eta, collapse = ", ")))
cat(sprintf("gamma (Z on visit rate): %s   (true %s)\n",
            paste(round(fit$gamma, 3), collapse = ", "), gamma))
cat(sprintf("Del  (skewness):        %s   (true %s)\n",
            paste(round(fit$Del, 3), collapse = ", "),
            paste(Del, collapse = ", ")))
if (!is.null(fit$logl_obs))
  cat(sprintf("\nObserved log-likelihood %.1f | AIC %.1f | BIC %.1f\n",
              fit$logl_obs, fit$AIC, fit$BIC))
cat("\nDone.\n")
