#' STIOT initial value generation
#'
#' initial value generation
#' @param ID 
#' @param Y 
#' @param X
#' @param Z
#' @param Time description 
#' @return the initial values
#' @examples 
#' @export
#' Fast method-of-moments warm-start (replaces the slow selm + reReg init).
#'
#' The legacy stiot_est_init fits sn::selm to the MARGINAL Y (conflating the
#' within-subject error Sige with the between-subject random effect b) and
#' reReg to the recurrent times -- both slow and poorly targeted. This routine
#' instead respects the hierarchy Y_ij = beta X_ij + b_i + eps_ij:
#'   * beta : OLS (closed form).
#'   * Sige : pooled WITHIN-subject residual covariance (eps only).
#'   * Gam  : Cov(subject-mean residuals) - Sige * mean(1/m_i)  (between, = Var b),
#'            minus the skew outer product; PD-repaired by eigenvalue flooring.
#'   * Del  : from the sign/size of the subject-mean-residual skewness (modest).
#'   * gamma: Poisson GLM of per-subject event count on Z with log-exposure offset.
#'   * lambda: Breslow baseline increments at unique times given gamma.
#'   * eta = 0, nu = nu_value (fixed). Format matches stiot_est_init exactly.
stiot_est_init_fast <- function(ID, Y, X, Z, Time, censor = NULL, nu_value = 10) {
  uid <- unique(ID); n <- length(uid); K <- ncol(Y)
  Xi <- cbind(1, as.matrix(X))                       # intercept first (mirrors selm)
  beta_cp <- solve(crossprod(Xi), crossprod(Xi, Y))  # (1+pX) x K
  resid   <- Y - Xi %*% beta_cp                      # N x K
  rid <- split(seq_len(nrow(Y)), factor(ID, levels = uid))
  mi  <- lengths(rid)
  rbar <- t(vapply(rid, function(ix) colMeans(resid[ix, , drop = FALSE]), numeric(K)))  # n x K
  # within-subject (error) covariance
  Wss <- matrix(0, K, K); dfw <- 0
  for (ix in rid) if (length(ix) > 1) {
    rr <- resid[ix, , drop = FALSE]; rc <- sweep(rr, 2, colMeans(rr))
    Wss <- Wss + crossprod(rc); dfw <- dfw + (length(ix) - 1)
  }
  Sige_init <- if (dfw > 0) Wss / dfw else crossprod(resid) / nrow(resid)
  # between-subject (random effect) covariance by moments
  Cb <- stats::cov(rbar)
  Gam_raw <- Cb - Sige_init * mean(1 / mi)
  sk <- apply(rbar, 2, function(z) { z <- z - mean(z); s <- stats::sd(z)
                                     if (s <= 0) 0 else mean((z / s)^3) })
  Del_init <- as.matrix(sign(sk) * pmin(abs(sk), 1) * 0.3 *
                        sqrt(pmax(diag(as.matrix(Gam_raw)), 1e-3)))
  Gam_init <- Gam_raw - Del_init %*% t(Del_init)
  # PD repair via eigenvalue floor
  ev <- eigen((Gam_init + t(Gam_init)) / 2, symmetric = TRUE)
  Gam_init <- ev$vectors %*% diag(pmax(ev$values, 1e-3), K) %*% t(ev$vectors)
  # recurrent-event Cox seed: Poisson GLM of event count on Z (offset = log exposure)
  Zm <- as.matrix(Z)
  Ci <- if (is.null(censor)) vapply(rid, function(ix) max(Time[ix]), numeric(1)) else censor
  pois <- tryCatch(stats::glm(mi ~ Zm, family = stats::poisson(),
                              offset = log(pmax(Ci, 1e-3))), error = function(e) NULL)
  gamma_init <- if (is.null(pois)) matrix(0, ncol(Zm), 1) else matrix(stats::coef(pois)[-1], ncol = 1)
  # Breslow baseline given gamma: dLam0(t) = d(t) / sum_{Ci>=t} exp(gamma'Z)
  expZg <- as.vector(exp(Zm %*% gamma_init))
  ut <- sort(unique(Time)); d_t <- as.numeric(table(factor(Time, levels = ut)))
  # S0(t) = sum over subjects with Ci >= t of expZg : descending-time reverse cumsum
  oC <- order(Ci, decreasing = TRUE); Cs <- Ci[oC]; Ws <- expZg[oC]; cw <- cumsum(Ws)
  natrisk <- length(Ci) - findInterval(ut, sort(Ci))          # # subjects with Ci >= ut (ties via <)
  S0_t <- cw[pmax(natrisk, 1)]; S0_t[natrisk == 0] <- cw[length(cw)]
  inc <- d_t / pmax(S0_t, 1e-8)
  lambda_init <- cbind(ut, inc)
  list(beta = t(beta_cp), Sige = Sige_init, eta = matrix(rep(0, K), ncol = 1),
       gamma = gamma_init, lambda = lambda_init, Gam = Gam_init, Del = Del_init,
       nu = if (nu_value > 10) 10 else nu_value)
}

stiot_est_init <- function(ID, Y, X, Z,Time) {
  #lmfit <- lm(Y ~ X)
  
  n <- length(unique(ID))
  K <- dim(Y)[2]
  Nm <- length(Time)
  
  
  STfit <- sn::selm(Y~X,family = "ST")

  #beta_init <- t(STfit@param$cp$beta[-1,])
  beta_init <- STfit@param$cp$beta
  Sige_init <- STfit@param$cp$var.cov
  # selm's centered parameters can be NULL when the fitted ST df is small
  # (CP moments don't exist); fall back to OLS for the regression init.
  if (is.null(beta_init) || !is.matrix(beta_init) ||
      is.null(Sige_init) || !is.matrix(Sige_init)) {
    lmfit_fb <- stats::lm(Y ~ X)
    bfb <- stats::coef(lmfit_fb)
    if (!is.matrix(bfb)) bfb <- as.matrix(bfb)
    beta_init <- bfb
    res_fb <- stats::residuals(lmfit_fb)
    Sige_init <- crossprod(res_fb) / NROW(res_fb)
  }
  eta_init <- matrix(rep(0,K), ncol = 1)
  
  # beta_init <- coef(lmfit)
  # Sige_init <- (t(lmfit$residuals) %*% lmfit$residuals) / n
  # 
  # eta_init <- matrix(rep(0,K), ncol = 1)
  #eta_init <- matrix(rnorm(K), ncol = 1)
  
  #timefit <-
  #  coxph(Surv(Time, rep(1, Nm)) ~.-ID, data = left_join(tibble(ID),data.frame(ID=unique(ID),Z),by = join_by(ID)),id = ID, method = "breslow")
  #reReg(Recur(Time, STUDY_ID) ~Z1+Z2+Z3, data = data_sim)
  Z_obs <- as.data.frame(as.matrix(Z)[match(ID, unique(ID)), , drop = FALSE])
  colnames(Z_obs) <- colnames(Z)
  timefit <- reReg::reReg(as.formula(paste("reReg::Recur(Time, ID) ~ ",paste(colnames(Z),collapse= "+"))), data =  cbind(data.frame(ID = ID), Z_obs))
  
  gamma_init <- as.matrix((as.vector(drop(coef(
    timefit
  )))))
  
  lam_temp <- cbind(timefit$Lam0(sort(unique(Time))) * exp(timefit$log.muZ),sort(unique(Time)))
  lam_temp <- lam_temp[order(lam_temp[,1]),]
  
  Nm_uni <- length(unique(Time))
  
  
  
  lambda_init <-
    cbind(lam_temp[, 2], lam_temp[1:Nm_uni, 1] - c(0, lam_temp[1:(Nm_uni - 1), 1]))
  
  
  dpO <- STfit@param$dp$Omega
  dpA <- STfit@param$dp$alpha
  dpN <- STfit@param$dp$nu
  if (is.null(dpO) || is.null(dpA) || is.null(dpN)) {
    Del_init <- matrix(0, K, 1)
    Gam_init <- diag(K)
    nu_init  <- 10
  } else {
    Del_init <- expm::sqrtm(dpO) %*% dpA / sqrt(1 + sum(dpA^2))
    Gam_init <- dpO - Del_init %*% t(Del_init)
    nu_init  <- dpN
    if (nu_init > 10) nu_init <- 10
  }
  
  
  list(
    beta = t(beta_init),
    Sige = Sige_init,
    eta = eta_init,
    gamma = gamma_init,
    lambda = lambda_init,
    Gam = Gam_init,
    Del = Del_init,
    nu = nu_init
  )
}



#' Summarize MCMC results for Skew-T
#'
#' Summarize MCMC results
#' @param para_sample
#' @param eta 
#' @return a list of important poster expecation
#' @examples 
#' @export
MCsum_fun <- function(para_sample,eta){
  K <- dim(para_sample)[2]-2
  bb <- para_sample[,1:K]
  VV <- para_sample[,K+1]
  #VV <- exp(para_sample[,4])
  UU <- para_sample[,K+2]
  
  Nm <- dim(bb)[1]
  
  Eb <- colMeans(bb)
  Ebb <- (t(bb) %*% bb)/Nm
  
  Eexpb_eta <- mean(exp(bb %*% eta))
  Eb_expb_eta <- colMeans(bb * as.vector(exp(bb %*% eta)))
  
  bb_temp <- bb * sqrt(as.vector(exp(bb %*% eta)))
  Ebb_expb_eta <-  (t(bb_temp) %*% bb_temp)/Nm
  
  EVUB <- colMeans(bb*UU*VV)
  EVB <- colMeans(bb*VV)
  #EVU2 <- colMeans(bb*UU^2)
  EVU2 <- mean(VV*UU^2)
  EVU <- mean(VV*UU)
  
  bbV_temp <- bb * sqrt(VV)
  EVbb <-  (t(bbV_temp) %*% bbV_temp)/Nm
  
  #ElogV <- mean(para_sample[,4])
  ElogV <- mean(log(VV))
  EV <- mean(VV)
  
  EU <- mean(UU)
  
  list(
    Eb = Eb, # E[b] K x 1
    Ebb = Ebb, # E[b b ^{T}] K x K
    Eexpb_eta = Eexpb_eta, # E[exp(eta ^{T} b)] scalar
    Eb_expb_eta = Eb_expb_eta, # E[b exp(eta ^{T} b)] K by 1
    Ebb_expb_eta = Ebb_expb_eta, # E[b b^{T} exp(eta ^{T} b)]
    EVUB = EVUB, # E[b |U|  V] K x 1
    EVB = EVB, # E[b V] K x 1
    EVU2 = EVU2, # E[b U^2] E[V U^2] 1*1
    EVbb = EVbb, # E[V b b^{T}] K x K
    ElogV = ElogV, # E[Log(V)] scalar
    EVU = EVU, # E[V U] scalar
    EV = EV, # E[V] scalar
    EU=EU # E[U] scalar
  )
}

cfvalfun <- function(nu) {
  -sqrt(nu/pi)*gamma((nu-1)/2)/gamma(nu/2)
}

cumhaz_from_lambda <- function(lambda, Ci_list) {
  idx <- findInterval(Ci_list, lambda[, 1])
  cum_lambda <- cumsum(lambda[, 2])
  out <- numeric(length(Ci_list))
  keep <- idx > 0
  out[keep] <- cum_lambda[idx[keep]]
  out
}

#' Cluster-robust (Liang-Zeger) standard errors for the longitudinal mean
#' coefficients `beta`.
#'
#' The model-based / profile-likelihood SEs (PLFD, PFDS, BHHH) build the beta
#' score by subtracting the in-sample posterior mean E[b_i | Y_i, events_i].
#' For a covariate that is CONSTANT WITHIN SUBJECT (e.g. an intercept, or a
#' baseline/subject-level covariate Z), that covariate is collinear with the
#' random intercept b_i, so the score residual then carries only the
#' *conditional* within-subject variance Var(b_i | data) (which shrinks toward
#' 0 with the number of repeated measures), whereas the true sampling
#' variability of beta across datasets is driven by the *marginal*
#' between-subject variance of b_i (which does not vanish). The result is that
#' the model-based SEs systematically under-cover such coefficients
#' (the EBLUP "plug-in understates prediction variance" problem).
#'
#' This function returns the cluster-robust (subject-clustered, HC0) sandwich
#' SE built from MARGINAL residuals R_i = Y_i - X_i beta (which retain b_i),
#' i.e. the textbook robust SE for a covariate effect in clustered data. It is
#' the recommended SE for coefficients on subject-constant covariates. For
#' covariates that vary WITHIN subject (orthogonal to b_i), the model-based SE
#' is appropriate and the cluster-robust SE will be conservative; use
#' `which_subject_constant()` to pick per column.
#'
#' @param Y all_n x K outcome matrix
#' @param X all_n x p_X design matrix (same one fit, including intercept column)
#' @param ID length-all_n subject id vector
#' @param beta_hat K x p_X estimated coefficient matrix
#' @return K x p_X matrix of cluster-robust SEs, aligned with `beta_hat`
beta_cluster_robust_se <- function(Y, X, ID, beta_hat) {
  Y <- as.matrix(Y); X <- as.matrix(X)
  K <- ncol(Y); pX <- ncol(X)
  XtX_inv <- solve(crossprod(X))
  R <- Y - X %*% t(beta_hat)               # all_n x K marginal residuals (retain b_i)
  uid <- unique(ID)
  meat <- matrix(0, pX * K, pX * K)        # ordering: vec(X_i' R_i), outcome-major
  for (s in uid) {
    idx <- which(ID == s)
    g <- as.vector(crossprod(X[idx, , drop = FALSE], R[idx, , drop = FALSE]))
    meat <- meat + tcrossprod(g)
  }
  bread <- kronecker(diag(K), XtX_inv)
  V <- bread %*% meat %*% bread            # ordering: position (k-1)*pX + l -> beta_hat[k,l]
  se_vec <- sqrt(pmax(diag(V), 0))
  matrix(se_vec, nrow = K, ncol = pX, byrow = TRUE)
}

#' Flag design-matrix columns that are constant within every subject.
#' Such columns (intercept, subject-level covariates) are collinear with the
#' random intercept and need the cluster-robust SE; columns that vary within
#' subject are well-served by the model-based SE.
which_subject_constant <- function(X, ID, tol = 1e-10) {
  X <- as.matrix(X)
  apply(X, 2, function(col) {
    rng <- tapply(col, ID, function(v) if (length(v) > 1) diff(range(v)) else 0)
    all(rng < tol)
  })
}

posterior_raw_moments <- function(posteriorE_raw, eta, K) {
  posteriorE <- lapply(posteriorE_raw, MCsum_fun, eta = eta)
  info <- lapply(posteriorE_raw, function(tres) {
    bb <- tres[, 1:K, drop = FALSE]
    exp_term <- as.vector(exp(bb %*% eta))
    Eb_expb_eta <- colMeans(bb * exp_term)
    bb_temp <- bb * sqrt(exp_term)
    Ebb_expb_eta <- crossprod(bb_temp) / nrow(bb_temp)
    list(
      Eexpb_eta = mean(exp_term),
      Eb_expb_eta = Eb_expb_eta,
      Ebb_expb_eta = Ebb_expb_eta
    )
  })

  Eb_info_stack <- do.call(rbind, lapply(info, function(x) c(x$Eexpb_eta, x$Eb_expb_eta)))
  Ebb_expb_eta_stack <- do.call(rbind, lapply(info, function(x) as.vector(x$Ebb_expb_eta)))

  list(
    posteriorE = posteriorE,
    Eb_info_stack = Eb_info_stack,
    Ebb_expb_eta_stack = Ebb_expb_eta_stack
  )
}

# Adapter: convert the stacked output of Gibbs_moments_all() into the
# (posteriorE, Eb_info_stack, Ebb_expb_eta_stack) structure that downstream
# M-step code expects. Equivalent to posterior_raw_moments() but consumes
# moments computed inside C++ instead of raw Gibbs draws.
moments_to_posterior_stats <- function(moments, K) {
  n <- length(moments$Eexpb_eta)
  posteriorE <- vector("list", n)
  for (ii in seq_len(n)) {
    posteriorE[[ii]] <- list(
      Eb            = moments$Eb[ii, ],
      Ebb           = moments$Ebb[, , ii],
      Eexpb_eta     = moments$Eexpb_eta[ii],
      Eb_expb_eta   = moments$Eb_expb_eta[ii, ],
      Ebb_expb_eta  = moments$Ebb_expb_eta[, , ii],
      EVUB          = moments$EVUB[ii, ],
      EVB           = moments$EVB[ii, ],
      EVU2          = moments$EVU2[ii],
      EVbb          = moments$EVbb[, , ii],
      ElogV         = moments$ElogV[ii],
      EVU           = moments$EVU[ii],
      EV            = moments$EV[ii],
      EU            = moments$EU[ii]
    )
  }
  Eb_info_stack <- cbind(moments$Eexpb_eta, moments$Eb_expb_eta)
  Ebb_expb_eta_stack <- t(apply(moments$Ebb_expb_eta, 3, as.vector))
  list(
    posteriorE = posteriorE,
    Eb_info_stack = Eb_info_stack,
    Ebb_expb_eta_stack = Ebb_expb_eta_stack
  )
}

#' PLFD profile-likelihood variance estimator
#'
#' Implements the PLFD method of Xu, Hadjipantelis & Wang (2020) JSS 93(2),
#' Section 3.1, equation (14): the observed information matrix is approximated
#' by the second-order forward-difference Hessian of the profile log-likelihood,
#'   I_o(i,j) = -[ pl(θ+δe_i+δe_j) - pl(θ+δe_i) - pl(θ+δe_j) + pl(θ) ] / δ²,
#' and the covariance matrix is I_o^{-1}.
#'
#' `profile_fn` must accept a numeric parameter vector and return the scalar
#' profile observed log-likelihood (with the infinite-dimensional nuisance
#' parameter Λ_0 already profiled out). Callers are responsible for ensuring
#' that `profile_fn` uses common random numbers across evaluations (e.g. by
#' calling set.seed() with a fixed value before each Monte-Carlo step), since
#' the finite-difference Hessian is otherwise dominated by MC noise.
#'
#' @param x0 numeric vector of parameter values at the MLE
#' @param profile_fn function(xx) -> scalar profile log-likelihood
#' @param delta finite-difference increment (JSS default: 1e-3)
#' @param verbose 0 silent, 1 progress, 2 echo each pl evaluation
#' @return list with components H (Hessian), I_o (-H), Covmat (I_o^{-1}),
#'   SE (sqrt of diag), pl0 (profile log-lik at x0), pl_i (single-perturbation
#'   values, length p), and grid (matrix of pl(θ+δe_i+δe_j) values, p×p, upper-triangular).
#' @export
stiot_plfd_var <- function(x0, profile_fn, delta, verbose = 0) {
  p <- length(x0)
  if (verbose > 0) cat("  PLFD: p =", p, ", delta =", signif(delta, 4), "\n")

  pl0 <- profile_fn(x0)
  if (!is.finite(pl0)) stop("PLFD: profile log-likelihood at x0 is not finite.")

  pl_i <- numeric(p)
  for (i in seq_len(p)) {
    x_pert <- x0
    x_pert[i] <- x_pert[i] + delta
    pl_i[i] <- profile_fn(x_pert)
    if (verbose > 1) cat("    pl_i[", i, "] =", pl_i[i], "\n")
  }

  H <- matrix(0, p, p)
  pl_ij_grid <- matrix(NA_real_, p, p)
  for (i in seq_len(p)) {
    for (j in i:p) {
      x_pert <- x0
      x_pert[i] <- x_pert[i] + delta
      x_pert[j] <- x_pert[j] + delta
      pl_ij <- profile_fn(x_pert)
      pl_ij_grid[i, j] <- pl_ij
      H[i, j] <- (pl_ij - pl_i[i] - pl_i[j] + pl0) / (delta * delta)
      H[j, i] <- H[i, j]
    }
    if (verbose > 0) cat("    PLFD row ", i, "/", p, " done\n", sep = "")
  }

  I_o <- -H
  Covmat <- tryCatch(solve(I_o),
                     error = function(e) {
                       warning("PLFD: information matrix singular; using MASS::ginv.")
                       MASS::ginv(I_o)
                     })
  SE <- suppressWarnings(sqrt(diag(Covmat)))

  list(H = H, I_o = I_o, Covmat = Covmat, SE = SE,
       pl0 = pl0, pl_i = pl_i, grid = pl_ij_grid, delta = delta)
}




#' STIOT estimation only function
#'
#' STIOT estimation only function
#' @param para_sample
#' @param eta 
#' @return a list of important poster expecation
#' @examples 
#' @export
stiot_fnu_est_only <- function(ID,Y,X,Z,Time,censor,nbatch=1000,reltol=1e-3,ifpar = T,verbose = 1,nu_value = 5, ifboot=FALSE, paracl = NULL,NRmaxiter = 1000, pfreltol=1e-4,beta_init=NULL, Del_init=NULL,plhc = 1, ifintercetp=T,ifvar=T, cox_dilution_correct=FALSE, init_val=NULL, fast_init=FALSE,
                                fix_Del_zero=FALSE, gaussian_limit=FALSE, nu_sampler=1e6, fix_eta_zero=FALSE,
                                nbatch_min=NULL, ramp_tol=NULL, ramp_max_iter=100L, rao_blackwell=FALSE) {
  # SPEEDUP FLAG (opt-in, default off): adaptive E-step batch ramp.
  # When nbatch_min is supplied, early MCECM iterations -- which only need to
  # move theta into the neighbourhood of the MLE, not resolve it -- run the
  # Gibbs E-step at nbatch_min draws. Once the Del-change convergence metric
  # drops below ramp_tol (default 10*reltol), or after ramp_max_iter small-batch
  # iterations, the E-step switches to the full nbatch for the final
  # convergence phase; the reltol stopping rule is only armed at full batch, so
  # the converged fit has identical MC accuracy to a fixed-nbatch run.
  # With nbatch_min=NULL (default) behaviour is byte-for-byte unchanged.
  # COMPETING-MODEL FLAG (opt-in, default off): four orthogonal switches that
  # turn this full skew-t IOT estimator into reduced competitor fits. With all
  # four at their defaults the function is byte-for-byte identical to before.
  #   fix_Del_zero  : hold Del == 0 (skip the skew Del/Gam-skew M-step). [EXACT]
  #   gaussian_limit: force the sampler heavy-tail off (V_i ~= 1) by drawing the
  #                   E-step Gibbs at nu_sampler (large) and clamping cfval to its
  #                   finite large-nu limit -sqrt(2/pi). [APPROXIMATE -- large-nu
  #                   stand-in for V==1; the M-step-reported nu is left untouched.]
  #   nu_sampler    : the large nu used by the sampler when gaussian_limit=TRUE
  #                   (only read in that case; default 1e6).
  #   fix_eta_zero  : hold eta == 0 (non-informative observation times) by solving
  #                   only the gamma block of the (gamma,eta) Newton step. [EXACT]
  # Competitors: (A) Gaussian RE = fix_Del_zero+gaussian_limit; (B) skew-normal RE
  # = gaussian_limit only; (C) ignore IOT = fix_eta_zero. See HANDOFF / sim driver.
  # init_val: optional full warm-start list (beta,Sige,eta,gamma,lambda,Gam,Del,nu),
  # e.g. a previous fit. When supplied, the expensive stiot_est_init (sn::selm +
  # reReg::reReg) warm-up AND the fixed-Del reset are skipped and the MCEM starts
  # directly at init_val -- used by the cluster bootstrap (each resample's MLE is
  # near the full-data theta-hat, so it converges in a handful of iterations).
  # Valid for the bootstrap because resampled observation times are a sub-multiset
  # of the original, so init_val$lambda's time grid covers the resample.
  
  # Initialization
  if (verbose>1) cat(format(Sys.time(), "%a %b %d %X %Y")," Start\n")
  
  if (is.null(censor)) {
    Ci_list <- sapply(split(Time, ID), function(xx) xx[length(xx)])
  } else {
    Ci_list <- censor
  }
  
  mi_list <- as.vector(table(ID))
  all_n <- length(Time)
  p_Z <- dim(Z)[2]
  K <- dim(Y)[2]
  
  if (ifintercetp) {
    X <- cbind(1,X)
  }
  
  
  
  #T_CI_ind_mat <- outer(current_val$lambda[,1],Ci_list,"<=")
  TC_mat <- outer(Time,Ci_list,"<=")
  
  ID_uni <- unique(ID)
  n <- length(ID_uni)
  
  XtX <- t(X) %*% X
  YX <- t(Y) %*% X
  
  XtX_inv <- solve(XtX)
  #browser()
  beta_base <- YX %*% XtX_inv
  
  if (!is.null(init_val)) {
    # Full warm-start: skip costly selm + reReg init; start MCEM at init_val.
    current_val <- init_val
    # init_val$lambda lives on a DIFFERENT time grid (e.g. the original sample's),
    # which breaks the in-place M-step update lambda[,2]<-. Rebuild a Breslow
    # baseline on THIS data's unique times using the warm-start gamma.
    .ut <- sort(unique(Time)); .dt <- as.numeric(table(factor(Time, levels = .ut)))
    .expZg <- as.vector(exp(as.matrix(Z) %*% current_val$gamma))
    .nar <- length(Ci_list) - findInterval(.ut, sort(Ci_list))   # # at risk (Ci>=t)
    .cw <- cumsum(.expZg[order(Ci_list, decreasing = TRUE)])
    .S0 <- .cw[pmax(.nar, 1)]; .S0[.nar == 0] <- .cw[length(.cw)]
    current_val$lambda <- cbind(.ut, .dt / pmax(.S0, 1e-8))
  } else if (fast_init) {
    # Fast method-of-moments init (no selm/reReg).
    if (ifintercetp) {
      current_val <- stiot_est_init_fast(ID,Y,X[,-1],Z,Time,censor=Ci_list,nu_value=nu_value)
    } else {
      current_val <- stiot_est_init_fast(ID,Y,X,Z,Time,censor=Ci_list,nu_value=nu_value)
      current_val$beta <- current_val$beta[,-1]
    }
  } else if (ifintercetp) {
    current_val <- stiot_est_init(ID,Y,X[,-1],Z,Time)
  } else {
    current_val <- stiot_est_init(ID,Y,X,Z,Time)
    current_val$beta <- current_val$beta[,-1]
  }




  #current_val$beta <- beta_base

  if (!is.null(beta_init)) current_val$beta <- beta_init
  if (!is.null(Del_init)) current_val$Del <- Del_init
  #if (!is.null(nu_init)) current_val$nu <- nu_init
  
  
  old_val <- current_val
  current_lat <- c(rep(0,K),1,1)
  
  
  
  
  X_split <- split(as.data.frame(X) , ID)
  Time_split <- split(Time, ID)
  
  
  X_wb_sum <-
    as.matrix((do.call(rbind, lapply(
      X_split, colSums
    ))))
  
  Y_split <- split(as.data.frame(Y) , ID)
  
  #mi_list <- sapply(Y_split,function(xx) dim(xx)[1])
  
  Y_wb_sum <-
    as.matrix((do.call(rbind, lapply(
      Y_split, colSums
    ))))
  
  lambda_temp_numerator <- {.tt <- table(Time); as.vector(.tt[order(as.numeric(names(.tt)))])}#rowSums(outer(current_val$lambda[,1],Time,"=="))
  gc()
  # Parallel backend: with ifpar=TRUE the E-step runs via OpenMP inside
  # Gibbs_moments_all, and with ifpar=FALSE via serial lapply -- neither path
  # uses foreach anymore, so this function no longer creates its own worker
  # cluster (it used to spin up detectCores()-2 idle workers). A user-supplied
  # paracl is still registered for callers that rely on the registered backend.
  if (ifpar && !is.null(paracl)) {
    doParallel::registerDoParallel(paracl)
  }

  # Iteration starts

  current_val$nu <- nu_value
  # Fixed-Del start ONLY when neither a full warm-start nor an explicit Del_init
  # is supplied. (Previously this unconditionally clobbered Del_init with the
  # truth c(0.2,-0.2), silently disabling Del warm-starts and masking any
  # Del identifiability/multimodality.)
  if (is.null(init_val) && is.null(Del_init)) current_val$Del <- c(0.2,-0.2)

  # COMPETING-MODEL FLAG (opt-in, default off): seed the pinned parameters once,
  # BEFORE the first E-step, so the very first Gibbs sweep already sees them.
  # fix_Del_zero forces Del==0 (overrides the c(0.2,-0.2) start AND any Del_init,
  # since competitor A *requires* Del==0). fix_eta_zero forces eta==0.
  if (isTRUE(fix_Del_zero)) current_val$Del <- rep(0, K)
  if (isTRUE(fix_eta_zero)) current_val$eta <- rep(0, K)

  # SPEEDUP FLAG (opt-in, default off): adaptive nbatch ramp state.
  .ramp_active <- !is.null(nbatch_min)
  .ramped_up   <- FALSE
  if (.ramp_active && is.null(ramp_tol)) ramp_tol <- 10 * reltol

  for (iter in 1:1000) {

    # SPEEDUP FLAG (opt-in, default off): small-batch E-step until ramped up.
    nbatch_eff <- if (.ramp_active && !.ramped_up) as.integer(max(nbatch_min, 500L)) else as.integer(nbatch)

    # current_val$nu <- 10
    #current_val$Del <- c(0.2,-0.2)
    # COMPETING-MODEL FLAG (opt-in, default off): E-step nu/cfval override.
    # Default path => nu_eff = current_val$nu and cfval_eff = cfvalfun(current_val$nu),
    # i.e. exactly the original line. When gaussian_limit=TRUE we draw the Gibbs at
    # the large nu_sampler (V_i -> ~1) and CLAMP cfval to its finite large-nu limit
    # -sqrt(2/pi) (= lim_{nu->Inf} cfvalfun(nu)); the clamp is required because the
    # raw cfvalfun overflows to NaN/-Inf already by nu~1e4 (Gamma-ratio underflow),
    # which would otherwise poison the C++ U update (trn_mean / truncation bound).
    nu_eff    <- if (isTRUE(gaussian_limit)) nu_sampler else current_val$nu
    cfval_eff <- if (isTRUE(gaussian_limit)) -sqrt(2/pi) else cfvalfun(current_val$nu)
    current_cfval <- cfval_eff
    #current_cfval <- 0



    if (ifpar) {



      current_cumhaz <- cumhaz_from_lambda(current_val$lambda, Ci_list)
      # OpenMP-parallel E-step in C++: returns posterior moments only
      # (no raw draws). Replaces the foreach %dopar% Gibbs() loop.
      .gibbs_seed <- as.integer(sample.int(.Machine$integer.max, 1L))
      moments <- Gibbs_moments_all(
        Y_split     = lapply(Y_split, as.matrix),  # C++ as<arma::mat> needs matrices, not data.frames
        X_split     = lapply(X_split, as.matrix),
        Z           = as.matrix(Z),
        beta        = current_val$beta,
        Sige        = current_val$Sige,
        eta         = current_val$eta,
        gamma       = current_val$gamma,
        Del         = current_val$Del,
        Gam         = current_val$Gam,
        nu          = nu_eff,  # COMPETING-MODEL FLAG (opt-in, default off): nu_eff==current_val$nu unless gaussian_limit
        mi_vec      = as.integer(mi_list),
        cumHaz_vec  = as.numeric(current_cumhaz),
        cfval       = current_cfval,
        K           = K,
        nbatch      = nbatch_eff,
        initval     = current_lat,
        burnin_frac = 0.2,
        n_threads   = 0L,
        master_seed = .gibbs_seed,
        rao_blackwell = isTRUE(rao_blackwell)  # SPEEDUP FLAG (opt-in, default off)
      )
      posterior_stats <- moments_to_posterior_stats(moments, K)
      posteriorE <- posterior_stats$posteriorE
      Eb_info_stack <- posterior_stats$Eb_info_stack
      Ebb_expb_eta_stack <- posterior_stats$Ebb_expb_eta_stack
      # b_draws is a K x Nm x n cube; used by refresh_eta_moments() in the
      # NR inner loop to refresh eta-dependent moments without re-Gibbs.
      b_draws <- moments$b_draws
      posteriorE_raw <- NULL  # raw V/U draws no longer materialised

    } else {


      current_cumhaz <- cumhaz_from_lambda(current_val$lambda, Ci_list)
      posteriorE <-
        lapply(1:n, function(ii)
          Gibbs(
            Y = t(Y_split[[ii]]),
            X = t(X_split[[ii]]),
            Z = t(t(Z[ii, ])),
            Time = Time_split[[ii]],
            beta = current_val$beta,
            Sige = current_val$Sige,
            eta = current_val$eta,
            gamma = current_val$gamma,
            lambda = current_val$lambda,
            Del = current_val$Del,
            Gam = current_val$Gam,
            nu = nu_eff,  # COMPETING-MODEL FLAG (opt-in, default off): nu_eff==current_val$nu unless gaussian_limit
            mi = mi_list[[ii]],
            Ci = Ci_list[[ii]],
            cumHaz = current_cumhaz[[ii]],
            cfval = current_cfval,
            K = K,
            nbatch = nbatch_eff,
            initval = current_lat,
            scale = 1,
            verbose = 1
          ))
      
      posterior_stats <- posterior_raw_moments(posteriorE, current_val$eta, K)
      posteriorE_raw <- posteriorE
      posteriorE <- posterior_stats$posteriorE
      b_draws <- NULL  # non-parallel branch keeps raw draws instead

    }
    
    
    
    
    
    #cli_progress_done()
    
    # M-step
    
    # Update beta
    
    # beta_update_temp <- foreach (ii =1:n) %do% {
    #   #posteriorE[[ii]]$Eb %*% X_wb_sum[ii,] 
    #   outer(posteriorE[[ii]]$Eb, X_wb_sum[ii,] )
    # }
    Eb_stack <- t(sapply(posteriorE, function(xx) xx$Eb))
    beta_update_temp <- t(Eb_stack) %*% X_wb_sum
    
    current_val$beta <- beta_base -  beta_update_temp %*% XtX_inv
    
    # Update Sige
    
    Sige_temp <- lapply(seq_len(n), function(ii) {
      Yres <- t(as.matrix(Y_split[[ii]])-as.matrix(X_split[[ii]]) %*%  t(current_val$beta))-posteriorE[[ii]]$Eb
      Yres %*% t(Yres) - mi_list[[ii]]* posteriorE[[ii]]$Eb %*% t(posteriorE[[ii]]$Eb) + mi_list[[ii]]*posteriorE[[ii]]$Ebb
    })
    
    
    current_val$Sige <- Reduce("+",Sige_temp)/sum(mi_list)
    
    # update gamma and eta
    
    ## Compute exp(gamma * Z)
    
    #expZgamma <-  exp(as.matrix(Z) %*% current_val$gamma)
    
    
    ## Calculate S and U
    U_dot <- 0
    U <- 0
    lastIDval <- 0
    id <- 0
    #cli_progress_bar("Observation",total=all_n)
    
    
    lambda_temp_den <- vector(mode="numeric",length=length(current_val$lambda[,1]))
    
    #browser()
    for (iiii in  1:NRmaxiter) {
      #Eexpb_eta_stack <- sapply(posteriorE, function(xx) xx$Eexpb_eta)
      #Eb_expb_eta_stack <- t(sapply(posteriorE, function(xx) xx$Eb_expb_eta ))
      #Ebb_expb_eta_stack <- t(sapply(posteriorE, function(xx) as.vector(xx$Ebb_expb_eta )))
      expZgamma <-  exp(as.matrix(Z) %*% current_val$gamma)
      if (!is.null(b_draws)) {
        # Fast eta-only refresh from cached b draws (avoids re-running
        # MCsum_fun on full raw draws).
        .fresh <- refresh_eta_moments(b_draws, current_val$eta)
        Eexpb_eta_stack    <- as.vector(.fresh$Eexpb_eta)
        Eb_expb_eta_stack  <- .fresh$Eb_expb_eta
        Ebb_expb_eta_stack <- t(apply(.fresh$Ebb_expb_eta, 3, as.vector))
        Eb_info_stack      <- cbind(Eexpb_eta_stack, Eb_expb_eta_stack)
      } else {
        posterior_stats <- posterior_raw_moments(posteriorE_raw, current_val$eta, K)
        posteriorE <- posterior_stats$posteriorE
        Eb_info_stack <- posterior_stats$Eb_info_stack
        Ebb_expb_eta_stack <- posterior_stats$Ebb_expb_eta_stack
        Eexpb_eta_stack <- Eb_info_stack[,1]
        Eb_expb_eta_stack <- Eb_info_stack[,2:(K+1)]
      }

      expZgamma <- as.vector(expZgamma)
      
      
      S0_t <- as.vector(TC_mat %*% ( Eexpb_eta_stack*expZgamma))
      S1_t <- TC_mat %*% (cbind( Eexpb_eta_stack*Z, Eb_expb_eta_stack)*expZgamma)
      #S2_t_1 <- outer(Time,Ci_list,"<=") %*% t(apply(Z,1,function(xx) xx%*%t(xx)))*Eexpb_eta_stack*expZgamma
      
      expZgamma_sqrt <- sqrt(expZgamma)
      S2_t_2_temp_Z <- Z*expZgamma_sqrt
      
      #browser()
      S2_t_1_temp <- S2_t_2_temp_Z*sqrt(Eexpb_eta_stack)
      
      S2_t_1_s_temp <- apply(S2_t_1_temp,1,function(xx) xx%*% t(xx))
      if ("numeric" %in% class(S2_t_1_s_temp) )  {
        S2_t_1_s_temp <- t(t(S2_t_1_s_temp))
      } else {
        S2_t_1_s_temp <- t(S2_t_1_s_temp)
      }
      
      S2_t_1_s <- colSums((TC_mat %*% S2_t_1_s_temp)/S0_t)
      S2_t_1_sm <- matrix(S2_t_1_s,nrow=p_Z)
      
      
      S2_t_2_temp_b <- Eb_expb_eta_stack*expZgamma_sqrt
      S2_t_2_s <- colSums((TC_mat %*% t(sapply(1:n, function(ii) S2_t_2_temp_b[ii,] %*% t(S2_t_2_temp_Z[ii,]))))/S0_t)
      S2_t_2_sm <- matrix(S2_t_2_s,nrow=K)
      
      S2_t_4_s <- colSums((TC_mat %*%(Ebb_expb_eta_stack * expZgamma))/S0_t)
      
      S2_t_4_sm <- matrix(S2_t_4_s,nrow=K)
      
      Zbar <- S1_t/as.vector(S0_t)
      # cox_dilution_correct (EXPERIMENTAL, default FALSE): replace the untilted
      # posterior-mean frailty E[b|data] in the event term with the frailty-TILTED
      # posterior mean E[b e^{eta'b}]/E[e^{eta'b}] so both sides of the Cox score use
      # the same tilt. Heuristic de-attenuation of the O(1/m) regression-dilution bias
      # in (eta,gamma); makes the M-step solve a non-EM (bias-corrected) equation.
      Eb_event <- if (isTRUE(cox_dilution_correct)) (Eb_expb_eta_stack / Eexpb_eta_stack) else Eb_stack
      U <- mi_list %*% cbind(Z,Eb_event) - colSums(Zbar)
      
      S2_d_0 <- rbind(cbind(S2_t_1_sm,t(S2_t_2_sm)),cbind(S2_t_2_sm,S2_t_4_sm))
      
      U_dot <- t(Zbar) %*% Zbar - S2_d_0
      
      # COMPETING-MODEL FLAG (opt-in, default off): eta-pinned Newton step for
      # competitor C (non-informative observation times). When fix_eta_zero=TRUE,
      # eta is held at 0 (seeded in Block 0) and we solve ONLY the gamma sub-block
      # of the joint (gamma,eta) Newton system. With eta==0 the C++ frailty factor
      # exp(eta'b) collapses to 1, so the tilted moments degenerate and the gamma
      # block reduces exactly to the standard recurrent-event Breslow/Cox score;
      # restricting to the gamma block (rather than discarding the eta step) avoids
      # the near-degenerate eta block of U_dot when eta is pinned. Default path
      # (else) is byte-for-byte the original full (gamma,eta) Newton step.
      if (isTRUE(fix_eta_zero)) {
        Ud_g <- drop(solve(U_dot[1:p_Z, 1:p_Z, drop = FALSE]) %*% U[1:p_Z])
        current_val$gamma <- current_val$gamma - Ud_g
        # eta stays at 0 (never updated)
        if (sqrt(sum(Ud_g^2)) < 1e-3) break
      } else {
      Ud <- drop(solve(U_dot) %*% t(U))

      #if(sum(is.na(Ud))>0) browser()

      current_val$gamma <- current_val$gamma - Ud[1:p_Z]
      current_val$eta <- current_val$eta - Ud[(p_Z+1):(K+p_Z)]

      if( sqrt(sum(Ud^2)) < 1e-3) break
      }  # COMPETING-MODEL FLAG (opt-in, default off): end eta-pinned branch

      if (verbose>1){
        print(c(current_val$gamma,current_val$eta))
      }
    }



    #current_val$eta <- c(0,0)

    S0_t_time <- cbind(Time,S0_t)
    S0_t_time <- unique(S0_t_time)
    S0_t_time <- S0_t_time[order(S0_t_time[,1]),]

    #update lambda
    current_val$lambda[ ,2] <- lambda_temp_numerator/S0_t_time[,2]







    # Delta

    Del_temp_EVUB <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVUB))
    Del_temp_EVB <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVB))
    Del_temp_EVU2 <- sum(sapply(posteriorE ,function(xx) xx$EVU2))
    Del_temp_EVU <- sum(sapply(posteriorE ,function(xx) xx$EVU))
    Del_temp_EV <- sum(sapply(posteriorE ,function(xx) xx$EV))

    # COMPETING-MODEL FLAG (opt-in, default off): skip the skew Del update for
    # competitors that turn skewness off (fix_Del_zero, competitor A). Del stays
    # at its seeded 0 (Block 0). Default path runs the original update unchanged.
    if (!isTRUE(fix_Del_zero)) {
      current_val$Del  <- Del_temp_EVUB/Del_temp_EVU2
    }
    #current_val$Del <- c(1,-1)
    # Update Gamma

    Gamma_1 <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVbb))
    Gamma_2 <- Del_temp_EVUB %*% t(current_val$Del)
    Gamma_4 <- Del_temp_EVU2 * current_val$Del %*% t(current_val$Del)

    # Note (COMPETING-MODEL FLAG, opt-in): when fix_Del_zero=TRUE, Del==0 makes
    # Gamma_2 and Gamma_4 vanish algebraically, so this expression self-collapses
    # to Gamma_1/n = mean_i E[V_i b_i b_i']. Left unchanged to minimise the diff.
    current_val$Gam <- (Gamma_1 - Gamma_2 - t(Gamma_2) + Gamma_4)/n
    #current_val$Gam <- (Gamma_1 - Gamma_2 )/n
    #current_val$Gam <- matrix(c(1,0.1,0.1,1),ncol=2)
    
    # Update v
    
    SELogV <- sum(sapply(posteriorE ,function(xx) xx$ElogV)) #Reduce("+",lapply(posteriorE ,function(xx) xx$ElogV))
    SEV <- sum(sapply(posteriorE ,function(xx) xx$EV)) #Reduce("+",lapply(posteriorE ,function(xx) xx$EV))
    
    DelGamDel_temp <- drop(t(current_val$Del) %*% solve(current_val$Gam) %*% current_val$Del)




    # if (v_op$solution<1) {
    #   warning("The optimization for nu does not converges")
    #   print("The optimization for nu does not converges")
    #   #l1etaerr <- 0
    # } else {
    #   current_val$nu <- v_op$solution
    # }
    #
    #current_val$nu <- 10

    # COMPETING-MODEL FLAG (opt-in, default off): convergence metric.
    # The default metric keys on the Del change. When fix_Del_zero=TRUE, Del is
    # pinned at 0 every iteration so the Del-based metric is identically 0 from
    # iter 1, which would trigger a premature one-iteration break before the
    # OTHER parameters (beta,Sige,gamma,lambda,Gam) have converged. For that
    # competitor we instead key convergence on the Gam change (Gam still moves).
    # Default path (else) is byte-for-byte the original Del-based metric.
    if (isTRUE(fix_Del_zero)) {
      l1etaerr <- sum(abs(current_val$Gam - old_val$Gam))
    } else {
    l1etaerr <- sum(c(abs(current_val$Del - old_val$Del)))
    }
    
    if (verbose>1){
      cat(format(Sys.time(), "%a %b %d %X %Y"),sprintf("iter: %4d. err: %3.5f: eta: %3.5f,%3.5f;%3.5f\n", 
                                                       iter,l1etaerr, current_val$eta[1],current_val$eta[2],current_val$nu))
      #browser()
      print("beta:")
      print(current_val$beta)
      print("gamma:")
      print(current_val$gamma)
      #print(cov(Eb_stack))
      print("Sige:")
      print(current_val$Sige)
      print("eta:")
      print(current_val$eta)
      print("Delta:")
      print(current_val$Del)
      print("Gam:")
      print(current_val$Gam)
      print("nu:")
      print(current_val$nu)
    }  
    
    
    #if(abs(l1etaerr )>10) browser()
    
    # SPEEDUP FLAG (opt-in, default off): while in the small-batch phase the
    # reltol stop is NOT armed (small-batch error dips are MC noise); instead
    # the ramp_tol/ramp_max_iter rule switches to the full nbatch, after which
    # the original stopping rule applies unchanged.
    if (.ramp_active && !.ramped_up) {
      if (l1etaerr < ramp_tol || iter >= ramp_max_iter) {
        .ramped_up <- TRUE
        if (verbose > 0) cat(sprintf("nbatch ramp: full nbatch=%d from iter %d (err=%.5f)\n", nbatch, iter + 1, l1etaerr))
      }
    } else if (l1etaerr < reltol) break
    
    old_val <- current_val
    
    
  }
  #stopImplicitCluster()
  
  print("Point estimation finished")
  ## Calculate likelihood function

  
  
  
  if (verbose>0) cat(format(Sys.time(), "%a %b %d %X %Y"),"Finished\n")

  # Cluster-robust SE for beta (recommended for subject-constant covariate
  # coefficients, which the model-based SEs under-cover -- see
  # beta_cluster_robust_se()). Cheap; needs only Y, X, ID, beta_hat.
  current_val$SE_beta_cr      <- beta_cluster_robust_se(Y, X, ID, current_val$beta)
  current_val$beta_const_cols <- which_subject_constant(X, ID)

  # COMPETING-MODEL FLAG (opt-in, default off): record which competitor switches
  # were active so the simulation harness can label the fit without inferring it
  # from the (possibly all-zero) Del/eta. On the default path this is an all-FALSE
  # list (purely additive; does not change any estimate).
  current_val$competitor_flags <- list(fix_Del_zero = isTRUE(fix_Del_zero),
                                       gaussian_limit = isTRUE(gaussian_limit),
                                       nu_sampler = nu_sampler,
                                       fix_eta_zero = isTRUE(fix_eta_zero))

  return(current_val)

}


stiot_fnu_cv_loss <- function(current_val,ID,Y,X,Z,Time,censor, paracl = NULL,verbose=FALSE,ifpar=T) {
  
  # Initialization
  if (verbose>1) cat(format(Sys.time(), "%a %b %d %X %Y")," Start\n")
  
  if (is.null(censor)) {
    Ci_list <- sapply(split(Time, ID), function(xx) xx[length(xx)])
  } else {
    Ci_list <- censor
  }
  
  mi_list <- as.vector(table(ID))
  all_n <- length(Time)
  p_Z <- dim(Z)[2]
  K <- dim(Y)[2]
  
  # if (ifintercetp) {
  #   X <- cbind(1,X)
  # }
  
  
  
  #T_CI_ind_mat <- outer(current_val$lambda[,1],Ci_list,"<=")
  TC_mat <- outer(Time,Ci_list,"<=")
  
  ID_uni <- unique(ID)
  n <- length(ID_uni)
  
  # XtX <- t(X) %*% X
  # YX <- t(Y) %*% X
  # 
  # XtX_inv <- solve(XtX)
  # #browser()
  # beta_base <- YX %*% XtX_inv
  # 
  # if (ifintercetp) {
  #   current_val <- stiot_est_init(ID,Y,X[,-1],Z,Time)
  # } else {
  #   current_val <- stiot_est_init(ID,Y,X,Z,Time)
  #   current_val$beta <- current_val$beta[,-1]
  # }
  # 
  
  
  
  #current_val$beta <- beta_base
  
  
  
  old_val <- current_val
  current_lat <- c(rep(0,K),1,1)
  
  
  
  
  X_split <- split(as.data.frame(X) , ID)
  Time_split <- split(Time, ID)
  
  
  # X_wb_sum <-
  #   as.matrix((do.call(rbind, lapply(
  #     X_split, colSums
  #   ))))
  
  Y_split <- split(as.data.frame(Y) , ID)
  
  #mi_list <- sapply(Y_split,function(xx) dim(xx)[1])
  
  # Y_wb_sum <-
  #   as.matrix((do.call(rbind, lapply(
  #     Y_split, colSums
  #   ))))
  
  # lambda_temp_numerator <- as_tibble(table(Time_train)) %>% mutate(Time_train=as.numeric(Time_train))%>% arrange(Time_train) %>% pull(n)#rowSums(outer(current_val$lambda[,1],Time,"=="))
  gc()
  # Initial parallel
  #registerDoParallel(cores=4)
  if (ifpar) {
    if (is.null(paracl)){
      cltype <- if (.Platform$OS.type == "unix") "FORK" else "PSOCK"
      cl = parallel::makeCluster(parallel::detectCores()-2, type = cltype)
      on.exit(parallel::stopCluster(cl))
      doParallel::registerDoParallel(cl)
    } else {
      doParallel::registerDoParallel(paracl)
    }
  }

  # Iteration starts

  # current_val$nu <- nu_value
  # current_val$Del <- c(0.2,-0.2)
  
  print("Point estimation finished")
  ## Calculate likelihood function
  
  
  
 
  
  nsample <- 2000
  
  # --- Pre-calculate expensive parameters ONCE ---
  # This is much more efficient than doing it inside the loop
  inSige_val <- solve(current_val$Sige)
  ltSige_val <- log(det(current_val$Sige))
  inGam_val <- solve(current_val$Gam)
  ltGam_val <- log(det(current_val$Gam))
  
  # --- Parallel loop over subjects ---
  # You must export the Rcpp function and required packages to the workers
  logl_obs_all <- foreach(
    ii=1:n, 
    .combine=c,
    .export = c("cv_subject_loglik_mc")
    # .packages = c("..."), # e.g., your package containing logl_one_obs_c
    # .export = c("logl_one_obs_c") # If not in a package
  ) %dopar% {
    
    # --- Pre-calculate values for subject ii ---
    Y_ii <- t(Y_split[[ii]])
    X_ii <- t(X_split[[ii]])
    Z_ii <- t(t(Z[ii, ]))
    Time_ii <- Time_split[[ii]]
    mi_ii <- mi_list[[ii]]
    Ci_ii <- Ci_list[[ii]]

    cv_subject_loglik_mc(
      Y = Y_ii,
      X = X_ii,
      Z = Z_ii,
      Time = Time_ii,
      beta = current_val$beta,
      inSige = inSige_val,
      ltSige = ltSige_val,
      eta = current_val$eta,
      gamma = current_val$gamma,
      lambda = current_val$lambda,
      Del = current_val$Del,
      Gam = current_val$Gam,
      inGam = inGam_val,
      ltGam = ltGam_val,
      nu = current_val$nu,
      mi = mi_ii,
      Ci = Ci_ii,
      K = K,
      nsample = nsample
    )
  }
  
  logl_obs <- sum(logl_obs_all)
  
  #num_para <- (prod(dim(current_val$beta))+ K*(K+1)/2 + K+prod(dim(current_val$gamma))+K+K*(K+1)/2+1)
  
  #BIC <- -2*logl_obs + num_para*log(n)
  #AIC <- -2*logl_obs + num_para*2
  
  #current_val$logl_obs <- logl_obs
  #current_val$BIC <- BIC
  #current_val$AIC <- AIC
  
  if (verbose>0) cat(format(Sys.time(), "%a %b %d %X %Y"),"CV loss Finished\n")
  
  #current_val$posteriorE_raw <- posteriorE_raw
  
  return(logl_obs)
  
}




#' STIOT main function
#'
#' STIOT main function
#' @param para_sample
#' @param eta 
#' @return a list of important poster expecation
#' @examples 
#' @export
stiot_fnu_est <- function(ID,Y,X,Z,Time,censor,nbatch=1000,reltol=1e-3,ifpar = T,verbose = 1,nu_value = 5, ifboot=FALSE, paracl = NULL,NRmaxiter = 1000, pfreltol=1e-4,beta_init=NULL, Del_init=NULL,plhc = 1, ifintercetp=T,ifvar=T, cox_dilution_correct=FALSE, init_val=NULL, fast_init=FALSE,
                          fix_Del_zero=FALSE, gaussian_limit=FALSE, nu_sampler=1e6, fix_eta_zero=FALSE,
                          nbatch_min=NULL, ramp_tol=NULL, ramp_max_iter=100L, rao_blackwell=FALSE,
                          nsample_logl=2000) {
  # COMPETING-MODEL FLAG (opt-in, default off): four orthogonal switches that
  # turn this full skew-t IOT estimator into reduced competitor fits. With all
  # four at their defaults the function is byte-for-byte identical to before.
  #   fix_Del_zero  : hold Del == 0 (skip the skew Del/Gam-skew M-step). [EXACT]
  #   gaussian_limit: force the sampler heavy-tail off (V_i ~= 1) by drawing the
  #                   E-step Gibbs at nu_sampler (large) and clamping cfval to its
  #                   finite large-nu limit -sqrt(2/pi). [APPROXIMATE -- large-nu
  #                   stand-in for V==1; the M-step-reported nu is left untouched.]
  #   nu_sampler    : the large nu used by the sampler when gaussian_limit=TRUE
  #                   (only read in that case; default 1e6).
  #   fix_eta_zero  : hold eta == 0 (non-informative observation times) by solving
  #                   only the gamma block of the (gamma,eta) Newton step. [EXACT]
  # Competitors: (A) Gaussian RE = fix_Del_zero+gaussian_limit; (B) skew-normal RE
  # = gaussian_limit only; (C) ignore IOT = fix_eta_zero. See HANDOFF / sim driver.

  # Initialization
  if (verbose>1) cat(format(Sys.time(), "%a %b %d %X %Y")," Start\n")
  
  if (is.null(censor)) {
    Ci_list <- sapply(split(Time, ID), function(xx) xx[length(xx)])
  } else {
    Ci_list <- censor
  }
  
  mi_list <- as.vector(table(ID))
  all_n <- length(Time)
  p_Z <- dim(Z)[2]
  K <- dim(Y)[2]
  
  if (ifintercetp) {
    X <- cbind(1,X)
  }
  
  
  
  #T_CI_ind_mat <- outer(current_val$lambda[,1],Ci_list,"<=")
  TC_mat <- outer(Time,Ci_list,"<=")
  
  ID_uni <- unique(ID)
  n <- length(ID_uni)
  
  XtX <- t(X) %*% X
  YX <- t(Y) %*% X
  
  XtX_inv <- solve(XtX)
  #browser()
  beta_base <- YX %*% XtX_inv
  
  if (!is.null(init_val)) {
    # Full warm-start: skip costly selm + reReg init; start MCEM at init_val.
    current_val <- init_val
    # init_val$lambda lives on a DIFFERENT time grid (e.g. the original sample's),
    # which breaks the in-place M-step update lambda[,2]<-. Rebuild a Breslow
    # baseline on THIS data's unique times using the warm-start gamma.
    .ut <- sort(unique(Time)); .dt <- as.numeric(table(factor(Time, levels = .ut)))
    .expZg <- as.vector(exp(as.matrix(Z) %*% current_val$gamma))
    .nar <- length(Ci_list) - findInterval(.ut, sort(Ci_list))   # # at risk (Ci>=t)
    .cw <- cumsum(.expZg[order(Ci_list, decreasing = TRUE)])
    .S0 <- .cw[pmax(.nar, 1)]; .S0[.nar == 0] <- .cw[length(.cw)]
    current_val$lambda <- cbind(.ut, .dt / pmax(.S0, 1e-8))
  } else if (fast_init) {
    # Fast method-of-moments init (no selm/reReg).
    if (ifintercetp) {
      current_val <- stiot_est_init_fast(ID,Y,X[,-1],Z,Time,censor=Ci_list,nu_value=nu_value)
    } else {
      current_val <- stiot_est_init_fast(ID,Y,X,Z,Time,censor=Ci_list,nu_value=nu_value)
      current_val$beta <- current_val$beta[,-1]
    }
  } else if (ifintercetp) {
    current_val <- stiot_est_init(ID,Y,X[,-1],Z,Time)
  } else {
    current_val <- stiot_est_init(ID,Y,X,Z,Time)
    current_val$beta <- current_val$beta[,-1]
  }




  #current_val$beta <- beta_base

  if (!is.null(beta_init)) current_val$beta <- beta_init
  if (!is.null(Del_init)) current_val$Del <- Del_init
  #if (!is.null(nu_init)) current_val$nu <- nu_init
  
  
  old_val <- current_val
  current_lat <- c(rep(0,K),1,1)




  X_split <- split(as.data.frame(X) , ID)
  Time_split <- split(Time, ID)


  X_wb_sum <-
    as.matrix((do.call(rbind, lapply(
      X_split, colSums
    ))))

  Y_split <- split(as.data.frame(Y) , ID)
  
  #mi_list <- sapply(Y_split,function(xx) dim(xx)[1])
  
  Y_wb_sum <-
    as.matrix((do.call(rbind, lapply(
      Y_split, colSums
    ))))
  
  lambda_temp_numerator <- {.tt <- table(Time); as.vector(.tt[order(as.numeric(names(.tt)))])}#rowSums(outer(current_val$lambda[,1],Time,"=="))
  gc()
  # Initial parallel
  #registerDoParallel(cores=4)
  if (ifpar) {
    if (is.null(paracl)){
      cltype <- if (.Platform$OS.type == "unix") "FORK" else "PSOCK"
      cl = parallel::makeCluster(parallel::detectCores()-2, type = cltype)
      on.exit(parallel::stopCluster(cl))
      doParallel::registerDoParallel(cl)
    } else {
      doParallel::registerDoParallel(paracl)
    }
  }

  # Iteration starts

  current_val$nu <- nu_value
  # Fixed-Del start ONLY when neither a full warm-start nor an explicit Del_init
  # is supplied. (Previously this unconditionally clobbered Del_init with the
  # truth c(0.2,-0.2), silently disabling Del warm-starts and masking any
  # Del identifiability/multimodality.)
  if (is.null(init_val) && is.null(Del_init)) current_val$Del <- c(0.2,-0.2)

  # COMPETING-MODEL FLAG (opt-in, default off): seed the pinned parameters once,
  # BEFORE the first E-step, so the very first Gibbs sweep already sees them.
  # fix_Del_zero forces Del==0 (overrides the c(0.2,-0.2) start AND any Del_init,
  # since competitor A *requires* Del==0). fix_eta_zero forces eta==0.
  if (isTRUE(fix_Del_zero)) current_val$Del <- rep(0, K)
  if (isTRUE(fix_eta_zero)) current_val$eta <- rep(0, K)

  # SPEEDUP FLAG (opt-in, default off): adaptive nbatch ramp state (mirrors
  # stiot_fnu_est_only).
  .ramp_active <- !is.null(nbatch_min)
  .ramped_up   <- FALSE
  if (.ramp_active && is.null(ramp_tol)) ramp_tol <- 10 * reltol

  for (iter in 1:1000) {

    # SPEEDUP FLAG (opt-in, default off): small-batch E-step until ramped up.
    nbatch_eff <- if (.ramp_active && !.ramped_up) as.integer(max(nbatch_min, 500L)) else as.integer(nbatch)

    # current_val$nu <- 10
    #current_val$Del <- c(0.2,-0.2)
    # COMPETING-MODEL FLAG (opt-in, default off): E-step nu/cfval override.
    # Default path => nu_eff = current_val$nu and cfval_eff = cfvalfun(current_val$nu),
    # i.e. exactly the original line. When gaussian_limit=TRUE we draw the Gibbs at
    # the large nu_sampler (V_i -> ~1) and CLAMP cfval to its finite large-nu limit
    # -sqrt(2/pi) (= lim_{nu->Inf} cfvalfun(nu)); the clamp is required because the
    # raw cfvalfun overflows to NaN/-Inf already by nu~1e4 (Gamma-ratio underflow),
    # which would otherwise poison the C++ U update (trn_mean / truncation bound).
    nu_eff    <- if (isTRUE(gaussian_limit)) nu_sampler else current_val$nu
    cfval_eff <- if (isTRUE(gaussian_limit)) -sqrt(2/pi) else cfvalfun(current_val$nu)
    current_cfval <- cfval_eff
    #current_cfval <- 0
    
    
    
    if (ifpar) {
      
      
      
      current_cumhaz <- cumhaz_from_lambda(current_val$lambda, Ci_list)
      # OpenMP-parallel E-step in C++ (see stiot_fnu_est_only for description).
      .gibbs_seed <- as.integer(sample.int(.Machine$integer.max, 1L))
      moments <- Gibbs_moments_all(
        Y_split     = lapply(Y_split, as.matrix),  # C++ as<arma::mat> needs matrices, not data.frames
        X_split     = lapply(X_split, as.matrix),
        Z           = as.matrix(Z),
        beta        = current_val$beta,
        Sige        = current_val$Sige,
        eta         = current_val$eta,
        gamma       = current_val$gamma,
        Del         = current_val$Del,
        Gam         = current_val$Gam,
        nu          = nu_eff,  # COMPETING-MODEL FLAG (opt-in, default off): nu_eff==current_val$nu unless gaussian_limit
        mi_vec      = as.integer(mi_list),
        cumHaz_vec  = as.numeric(current_cumhaz),
        cfval       = current_cfval,
        K           = K,
        nbatch      = nbatch_eff,
        initval     = current_lat,
        burnin_frac = 0.2,
        n_threads   = 0L,
        master_seed = .gibbs_seed,
        rao_blackwell = isTRUE(rao_blackwell)  # SPEEDUP FLAG (opt-in, default off)
      )
      posterior_stats <- moments_to_posterior_stats(moments, K)
      posteriorE <- posterior_stats$posteriorE
      Eb_info_stack <- posterior_stats$Eb_info_stack
      Ebb_expb_eta_stack <- posterior_stats$Ebb_expb_eta_stack
      b_draws <- moments$b_draws
      posteriorE_raw <- NULL

    } else {
      
      
      current_cumhaz <- cumhaz_from_lambda(current_val$lambda, Ci_list)
      posteriorE <-
        lapply(1:n, function(ii)
          Gibbs(
            Y = t(Y_split[[ii]]),
            X = t(X_split[[ii]]),
            Z = t(t(Z[ii, ])),
            Time = Time_split[[ii]],
            beta = current_val$beta,
            Sige = current_val$Sige,
            eta = current_val$eta,
            gamma = current_val$gamma,
            lambda = current_val$lambda,
            Del = current_val$Del,
            Gam = current_val$Gam,
            nu = nu_eff,  # COMPETING-MODEL FLAG (opt-in, default off): nu_eff==current_val$nu unless gaussian_limit
            mi = mi_list[[ii]],
            Ci = Ci_list[[ii]],
            cumHaz = current_cumhaz[[ii]],
            cfval = current_cfval,
            K = K,
            nbatch = nbatch,
            initval = current_lat,
            scale = 1,
            verbose = 1
          ))
      
      posterior_stats <- posterior_raw_moments(posteriorE, current_val$eta, K)
      posteriorE_raw <- posteriorE
      posteriorE <- posterior_stats$posteriorE
      b_draws <- NULL  # non-parallel branch keeps raw draws instead

    }
    
    
    
    
    
    #cli_progress_done()
    
    # M-step
    
    # Update beta
    
    # beta_update_temp <- foreach (ii =1:n) %do% {
    #   #posteriorE[[ii]]$Eb %*% X_wb_sum[ii,] 
    #   outer(posteriorE[[ii]]$Eb, X_wb_sum[ii,] )
    # }
    Eb_stack <- t(sapply(posteriorE, function(xx) xx$Eb))
    beta_update_temp <- t(Eb_stack) %*% X_wb_sum
    
    current_val$beta <- beta_base -  beta_update_temp %*% XtX_inv
    
    # Update Sige
    
    Sige_temp <- lapply(seq_len(n), function(ii) {
      Yres <- t(as.matrix(Y_split[[ii]])-as.matrix(X_split[[ii]]) %*%  t(current_val$beta))-posteriorE[[ii]]$Eb
      Yres %*% t(Yres) - mi_list[[ii]]* posteriorE[[ii]]$Eb %*% t(posteriorE[[ii]]$Eb) + mi_list[[ii]]*posteriorE[[ii]]$Ebb
    })
    
    
    current_val$Sige <- Reduce("+",Sige_temp)/sum(mi_list)
    
    # update gamma and eta
    
    ## Compute exp(gamma * Z)
    
    #expZgamma <-  exp(as.matrix(Z) %*% current_val$gamma)
    
    
    ## Calculate S and U
    U_dot <- 0
    U <- 0
    lastIDval <- 0
    id <- 0
    #cli_progress_bar("Observation",total=all_n)
    
    
    lambda_temp_den <- vector(mode="numeric",length=length(current_val$lambda[,1]))
    
    #browser()
    for (iiii in  1:NRmaxiter) {
      #Eexpb_eta_stack <- sapply(posteriorE, function(xx) xx$Eexpb_eta)
      #Eb_expb_eta_stack <- t(sapply(posteriorE, function(xx) xx$Eb_expb_eta ))
      #Ebb_expb_eta_stack <- t(sapply(posteriorE, function(xx) as.vector(xx$Ebb_expb_eta )))
      expZgamma <-  exp(as.matrix(Z) %*% current_val$gamma)
      if (!is.null(b_draws)) {
        # Fast eta-only refresh from cached b draws (avoids re-running
        # MCsum_fun on full raw draws).
        .fresh <- refresh_eta_moments(b_draws, current_val$eta)
        Eexpb_eta_stack    <- as.vector(.fresh$Eexpb_eta)
        Eb_expb_eta_stack  <- .fresh$Eb_expb_eta
        Ebb_expb_eta_stack <- t(apply(.fresh$Ebb_expb_eta, 3, as.vector))
        Eb_info_stack      <- cbind(Eexpb_eta_stack, Eb_expb_eta_stack)
      } else {
        posterior_stats <- posterior_raw_moments(posteriorE_raw, current_val$eta, K)
        posteriorE <- posterior_stats$posteriorE
        Eb_info_stack <- posterior_stats$Eb_info_stack
        Ebb_expb_eta_stack <- posterior_stats$Ebb_expb_eta_stack
        Eexpb_eta_stack <- Eb_info_stack[,1]
        Eb_expb_eta_stack <- Eb_info_stack[,2:(K+1)]
      }

      expZgamma <- as.vector(expZgamma)
      
      
      S0_t <- as.vector(TC_mat %*% ( Eexpb_eta_stack*expZgamma))
      S1_t <- TC_mat %*% (cbind( Eexpb_eta_stack*Z, Eb_expb_eta_stack)*expZgamma)
      #S2_t_1 <- outer(Time,Ci_list,"<=") %*% t(apply(Z,1,function(xx) xx%*%t(xx)))*Eexpb_eta_stack*expZgamma
      
      expZgamma_sqrt <- sqrt(expZgamma)
      S2_t_2_temp_Z <- Z*expZgamma_sqrt
      
      #browser()
      S2_t_1_temp <- S2_t_2_temp_Z*sqrt(Eexpb_eta_stack)
      
      S2_t_1_s_temp <- apply(S2_t_1_temp,1,function(xx) xx%*% t(xx))
      if ("numeric" %in% class(S2_t_1_s_temp) )  {
        S2_t_1_s_temp <- t(t(S2_t_1_s_temp))
      } else {
        S2_t_1_s_temp <- t(S2_t_1_s_temp)
      }
      
      S2_t_1_s <- colSums((TC_mat %*% S2_t_1_s_temp)/S0_t)
      S2_t_1_sm <- matrix(S2_t_1_s,nrow=p_Z)
      
      
      S2_t_2_temp_b <- Eb_expb_eta_stack*expZgamma_sqrt
      S2_t_2_s <- colSums((TC_mat %*% t(sapply(1:n, function(ii) S2_t_2_temp_b[ii,] %*% t(S2_t_2_temp_Z[ii,]))))/S0_t)
      S2_t_2_sm <- matrix(S2_t_2_s,nrow=K)
      
      S2_t_4_s <- colSums((TC_mat %*%(Ebb_expb_eta_stack * expZgamma))/S0_t)
      
      S2_t_4_sm <- matrix(S2_t_4_s,nrow=K)
      
      Zbar <- S1_t/as.vector(S0_t)
      # cox_dilution_correct (EXPERIMENTAL, default FALSE): replace the untilted
      # posterior-mean frailty E[b|data] in the event term with the frailty-TILTED
      # posterior mean E[b e^{eta'b}]/E[e^{eta'b}] so both sides of the Cox score use
      # the same tilt. Heuristic de-attenuation of the O(1/m) regression-dilution bias
      # in (eta,gamma); makes the M-step solve a non-EM (bias-corrected) equation.
      Eb_event <- if (isTRUE(cox_dilution_correct)) (Eb_expb_eta_stack / Eexpb_eta_stack) else Eb_stack
      U <- mi_list %*% cbind(Z,Eb_event) - colSums(Zbar)
      
      S2_d_0 <- rbind(cbind(S2_t_1_sm,t(S2_t_2_sm)),cbind(S2_t_2_sm,S2_t_4_sm))
      
      U_dot <- t(Zbar) %*% Zbar - S2_d_0

      # COMPETING-MODEL FLAG (opt-in, default off): eta-pinned Newton step for
      # competitor C (non-informative observation times). When fix_eta_zero=TRUE,
      # eta is held at 0 (seeded in Block 0) and we solve ONLY the gamma sub-block
      # of the joint (gamma,eta) Newton system. With eta==0 the C++ frailty factor
      # exp(eta'b) collapses to 1, so the tilted moments degenerate and the gamma
      # block reduces exactly to the standard recurrent-event Breslow/Cox score;
      # restricting to the gamma block (rather than discarding the eta step) avoids
      # the near-degenerate eta block of U_dot when eta is pinned. Default path
      # (else) is byte-for-byte the original full (gamma,eta) Newton step.
      if (isTRUE(fix_eta_zero)) {
        Ud_g <- drop(solve(U_dot[1:p_Z, 1:p_Z, drop = FALSE]) %*% U[1:p_Z])
        current_val$gamma <- current_val$gamma - Ud_g
        # eta stays at 0 (never updated)
        if (sqrt(sum(Ud_g^2)) < 1e-3) break
      } else {
      Ud <- drop(solve(U_dot) %*% t(U))

      #if(sum(is.na(Ud))>0) browser()

      current_val$gamma <- current_val$gamma - Ud[1:p_Z]
      current_val$eta <- current_val$eta - Ud[(p_Z+1):(K+p_Z)]

      if( sqrt(sum(Ud^2)) < 1e-3) break
      }  # COMPETING-MODEL FLAG (opt-in, default off): end eta-pinned branch

      if (verbose>1){
        print(c(current_val$gamma,current_val$eta))
      }
    }
    
    
    
    #current_val$eta <- c(0,0)
    
    S0_t_time <- cbind(Time,S0_t)
    S0_t_time <- unique(S0_t_time)
    S0_t_time <- S0_t_time[order(S0_t_time[,1]),]
    
    #update lambda
    current_val$lambda[ ,2] <- lambda_temp_numerator/S0_t_time[,2]
    
    
    
    
    
    
    
    # Delta
    
    Del_temp_EVUB <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVUB))
    Del_temp_EVB <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVB))
    Del_temp_EVU2 <- sum(sapply(posteriorE ,function(xx) xx$EVU2))
    Del_temp_EVU <- sum(sapply(posteriorE ,function(xx) xx$EVU)) 
    Del_temp_EV <- sum(sapply(posteriorE ,function(xx) xx$EV)) 
    
    # COMPETING-MODEL FLAG (opt-in, default off): skip the skew Del update for
    # competitors that turn skewness off (fix_Del_zero, competitor A). Del stays
    # at its seeded 0 (Block 0). Default path runs the original update unchanged.
    if (!isTRUE(fix_Del_zero)) {
      current_val$Del  <- Del_temp_EVUB/Del_temp_EVU2
    }
    #current_val$Del <- c(1,-1)
    # Update Gamma

    Gamma_1 <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVbb))
    Gamma_2 <- Del_temp_EVUB %*% t(current_val$Del)
    Gamma_4 <- Del_temp_EVU2 * current_val$Del %*% t(current_val$Del)

    # Note (COMPETING-MODEL FLAG, opt-in): when fix_Del_zero=TRUE, Del==0 makes
    # Gamma_2 and Gamma_4 vanish algebraically, so this expression self-collapses
    # to Gamma_1/n = mean_i E[V_i b_i b_i']. Left unchanged to minimise the diff.
    current_val$Gam <- (Gamma_1 - Gamma_2 - t(Gamma_2) + Gamma_4)/n
    #current_val$Gam <- (Gamma_1 - Gamma_2 )/n  # Old formula without centering correction
    #current_val$Gam <- matrix(c(1,0.1,0.1,1),ncol=2)
    
    # Update v
    
    SELogV <- sum(sapply(posteriorE ,function(xx) xx$ElogV)) #Reduce("+",lapply(posteriorE ,function(xx) xx$ElogV))
    SEV <- sum(sapply(posteriorE ,function(xx) xx$EV)) #Reduce("+",lapply(posteriorE ,function(xx) xx$EV))
    
    DelGamDel_temp <- drop(t(current_val$Del) %*% solve(current_val$Gam) %*% current_val$Del)
    
    
    
    # v_obj_fun <- function(nu) n * nu/2*log(nu/2) - n*lgamma(nu/2) + 
    #   (nu/2-1) * SELogV -(nu+cfvalfun(nu)^2)*SEV/2+cfvalfun(nu)*Del_temp_EVU
    
    #v_obj_fun_d <- function(nu) (n+SELogV -SEV)/2+ 0.5*n*log(nu/2) - 0.5* n * pracma::psi(0,nu/2)
    #browser()
    #v_op <- optim(current_val$nu, function(xx) -v_obj_fun(xx),function(xx) -v_obj_fun_d(xx),method="L-BFGS-B",lower=0.001, upper=1000,control=list(trace=0))
    
    # optim(current_val$nu, function(xx) -v_obj_fun(xx),method="L-BFGS-B",lower=0.001, upper=1000,control=list(trace=0))
    
    # v_op <- nloptr(x0 =  current_val$nu,
    #                eval_f = function(x) -v_obj_fun(x),
    #                #eval_grad_f = function(x) -v_obj_fun_d(x),
    #                lb = 1,
    #                ub = Inf,
    #                opts = list("algorithm" = "NLOPT_LN_BOBYQA",
    #                            "xtol_rel" = 1.0e-8,
    #                            "print_level" = 0))
    
    # v_op <- optim(current_val$nu, function(xx) -v_obj_fun(exp(xx)),method="BFGS",control=list(trace=0))
    # v_op$par <- exp(v_op$par)
    
    # print(v_op)
    
    #if (v_op$convergence != 0) browser()
    #if (v_op$convergence != 0) stop("The optimization for nu does not converges")
    
    
    #l1etaerr <- sum(abs(current_val$eta - old_val$eta))/sum(abs(old_val$eta))
    #l1etaerr <- sum(abs(current_val$eta - old_val$eta))
    #l1etaerr <- sum(abs(current_val$beta - old_val$beta))
    
    
    
    # if (v_op$solution<1) {
    #   warning("The optimization for nu does not converges")
    #   print("The optimization for nu does not converges")
    #   #l1etaerr <- 0
    # } else {
    #   current_val$nu <- v_op$solution
    # }
    # 
    #current_val$nu <- 10

    # COMPETING-MODEL FLAG (opt-in, default off): convergence metric.
    # The default metric keys on the Del change. When fix_Del_zero=TRUE, Del is
    # pinned at 0 every iteration so the Del-based metric is identically 0 from
    # iter 1, which would trigger a premature one-iteration break before the
    # OTHER parameters (beta,Sige,gamma,lambda,Gam) have converged. For that
    # competitor we instead key convergence on the Gam change (Gam still moves).
    # Default path (else) is byte-for-byte the original Del-based metric.
    if (isTRUE(fix_Del_zero)) {
      l1etaerr <- sum(abs(current_val$Gam - old_val$Gam))
    } else {
    l1etaerr <- sum(c(abs(current_val$Del - old_val$Del)))
    }

    if (verbose>1){
      cat(format(Sys.time(), "%a %b %d %X %Y"),sprintf("iter: %4d. err: %3.5f: eta: %3.5f,%3.5f;%3.5f\n", 
                                                       iter,l1etaerr, current_val$eta[1],current_val$eta[2],current_val$nu))
      #browser()
      print("beta:")
      print(current_val$beta)
      print("gamma:")
      print(current_val$gamma)
      #print(cov(Eb_stack))
      print("Sige:")
      print(current_val$Sige)
      print("eta:")
      print(current_val$eta)
      print("Delta:")
      print(current_val$Del)
      print("Gam:")
      print(current_val$Gam)
      print("nu:")
      print(current_val$nu)
    }  
    
    
    #if(abs(l1etaerr )>10) browser()

    # SPEEDUP FLAG (opt-in, default off): while in the small-batch phase the
    # reltol stop is NOT armed (small-batch error dips are MC noise); instead
    # the ramp_tol/ramp_max_iter rule switches to the full nbatch, after which
    # the original stopping rule applies unchanged.
    if (.ramp_active && !.ramped_up) {
      if (l1etaerr < ramp_tol || iter >= ramp_max_iter) {
        .ramped_up <- TRUE
        if (verbose > 0) cat(sprintf("nbatch ramp: full nbatch=%d from iter %d (err=%.5f)\n", nbatch, iter + 1, l1etaerr))
      }
    } else if (l1etaerr < reltol) break

    old_val <- current_val


  }
  #stopImplicitCluster()

  print("Point estimation finished")

  ## --- Variance estimation: PLFD (Xu, Hadjipantelis & Wang 2020, JSS 93(2), §3.1) -----
  ## We approximate I_o by the second-order forward-difference Hessian of the
  ## profile log-likelihood pl_n(θ) = max_{Λ_0} log L(θ, Λ_0 | O).  The baseline
  ## hazard Λ_0 is profiled out by a Breslow-type closed-form update that uses
  ## posterior moments of b frozen at the MLE — exact to O(δ) in the small
  ## perturbation regime used here.  The observed log-likelihood is evaluated
  ## by Monte Carlo (cv_subject_loglik_mc, log-sum-exp stabilised) using common
  ## random numbers (set.seed before each subject call) so that the finite
  ## differences cancel MC noise to first order.

  if (verbose > 0) cat(format(Sys.time(), "%a %b %d %X %Y"), " Variance: PLFD start\n")

  # Frozen posterior samples of b at the MLE: list of (post-burnin) × K matrices.
  if (!is.null(posteriorE_raw)) {
    pe_b_samples <- lapply(posteriorE_raw, function(tres) tres[, 1:K, drop = FALSE])
  } else if (exists("b_draws", inherits = FALSE) && !is.null(b_draws)) {
    # New (parallel) path: b_draws is K x Nm x n cube; transpose to Nm x K per subject.
    pe_b_samples <- lapply(seq_len(n), function(i) t(b_draws[, , i]))  # drop=TRUE -> K x Nm; t() -> Nm x K
  } else {
    stop("No b draws available for variance estimation; re-run with ifpar=TRUE or save raw draws.")
  }

  # TC matrix on the unique-times grid (lambda[, 1] is sorted unique observation times).
  TC_unique_mat <- outer(current_val$lambda[, 1], Ci_list, "<=")

  beta_dims <- dim(current_val$beta)
  beta_length <- prod(beta_dims)
  Sige_len    <- K * (K + 1) / 2
  Gam_len     <- K * (K + 1) / 2

  # Γ is parameterised as Γ = L L' with L lower-triangular (Cholesky factor).
  # The PLFD perturbs the K(K+1)/2 free entries of L instead of the lower
  # triangle of Γ directly: PSD-ness is automatic for any L, so the finite-
  # difference probes never hit the boundary, eliminating the NaN-Hessian
  # cliff that occurs when Γ-space perturbations push Γ to non-PD.
  unpack_theta_plfd <- function(xx) {
    pos <- 0L
    beta_v <- matrix(xx[pos + seq_len(beta_length)], beta_dims[1], beta_dims[2])
    pos <- pos + beta_length
    Sige_v <- matrix(0, K, K)
    Sige_v[lower.tri(Sige_v, diag = TRUE)] <- xx[pos + seq_len(Sige_len)]
    Sige_v <- Sige_v + t(Sige_v) - diag(diag(Sige_v))
    pos <- pos + Sige_len
    eta_v <- matrix(xx[pos + seq_len(K)], ncol = 1);    pos <- pos + K
    gamma_v <- matrix(xx[pos + seq_len(p_Z)], ncol = 1); pos <- pos + p_Z
    Del_v <- xx[pos + seq_len(K)];                       pos <- pos + K
    L_v <- matrix(0, K, K)
    L_v[lower.tri(L_v, diag = TRUE)] <- xx[pos + seq_len(Gam_len)]
    Gam_v <- L_v %*% t(L_v)
    list(beta = beta_v, Sige = Sige_v, eta = eta_v, gamma = gamma_v,
         Del = Del_v, Gam = Gam_v)
  }

  # ∂Γ_tri / ∂L_tri Jacobian for delta-method SE in Γ-space.
  # Γ_tri / L_tri are the col-major lower-triangle (including diag) vectorisations.
  # ∂(L L')[r,c] / ∂L[rj,cj] = δ_{r,rj} L[c,cj] + δ_{c,rj} L[r,cj].
  chol_to_cov_jac <- function(Lmat) {
    Kc <- nrow(Lmat)
    idx <- which(lower.tri(Lmat, diag = TRUE), arr.ind = TRUE)
    m <- nrow(idx); J <- matrix(0, m, m)
    for (i in seq_len(m)) {
      r <- idx[i, 1]; c <- idx[i, 2]
      for (j in seq_len(m)) {
        rj <- idx[j, 1]; cj <- idx[j, 2]
        d <- 0
        if (rj == r) d <- d + Lmat[c, cj]
        if (rj == c) d <- d + Lmat[r, cj]
        J[i, j] <- d
      }
    }
    J
  }

  # COMPETING-MODEL FLAG (opt-in, default off): the profile likelihood must use
  # the SAME large sampler nu as the E-step under gaussian_limit, else pl0 is the
  # heavy-tail log-lik of a model we did not fit. cv_subject_loglik_mc (below)
  # inherits this large nu via .nu_pl, so the marginal it integrates matches the
  # near-Gaussian fit. Default path => nu_fixed_plfd == current_val$nu.
  nu_fixed_plfd   <- if (isTRUE(gaussian_limit)) nu_sampler else current_val$nu
  nsample_plfd    <- 80000L
  mc_seed_plfd    <- 1234567L

  profile_obs_logl <- function(xx) {
    th <- unpack_theta_plfd(xx)
    ev_S <- tryCatch(eigen(th$Sige, symmetric = TRUE, only.values = TRUE)$values,
                     error = function(e) NA_real_)
    ev_G <- tryCatch(eigen(th$Gam,  symmetric = TRUE, only.values = TRUE)$values,
                     error = function(e) NA_real_)
    if (any(!is.finite(ev_S)) || any(ev_S <= 0) ||
        any(!is.finite(ev_G)) || any(ev_G <= 0)) return(NA_real_)
    inSige_v <- solve(th$Sige); inGam_v <- solve(th$Gam)
    ltSige_v <- sum(log(ev_S)); ltGam_v <- sum(log(ev_G))

    # Profile Λ_0 with Breslow using frozen MLE posterior samples of b.
    Eexpb_eta_v <- vapply(pe_b_samples, function(B) mean(exp(B %*% th$eta)), numeric(1))
    expZgamma_v <- as.vector(exp(as.matrix(Z) %*% th$gamma))
    S0_t_unique <- as.vector(TC_unique_mat %*% (Eexpb_eta_v * expZgamma_v))
    lambda_v <- current_val$lambda
    lambda_v[, 2] <- lambda_temp_numerator / S0_t_unique
    if (any(!is.finite(lambda_v[, 2])) || any(lambda_v[, 2] <= 0)) return(NA_real_)

    # Sum-of-subjects observed log-lik via MC, with common random numbers per subject.
    # Re-bind enclosure variables as locals so foreach's auto-export ships them
    # to PSOCK workers (the nested-closure case is not picked up automatically).
    .seed_pl   <- mc_seed_plfd
    .nu_pl     <- nu_fixed_plfd
    .nsamp_pl  <- nsample_plfd
    .Y_split   <- Y_split
    .X_split   <- X_split
    .Z         <- Z
    .Time_split<- Time_split
    .mi_list   <- mi_list
    .Ci_list   <- Ci_list
    .K         <- K
    .nn        <- n
    .th        <- th
    .inSige    <- inSige_v
    .ltSige    <- ltSige_v
    .inGam     <- inGam_v
    .ltGam     <- ltGam_v
    .lambda_v  <- lambda_v
    ll_per_subj <- foreach (ii = 1:.nn, .combine = c, .packages = "SkewTIOT") %dopar% {
      set.seed(.seed_pl + ii)
      cv_subject_loglik_mc(
        Y = t(.Y_split[[ii]]),
        X = t(.X_split[[ii]]),
        Z = t(t(.Z[ii, ])),
        Time = .Time_split[[ii]],
        beta = .th$beta,
        inSige = .inSige,
        ltSige = .ltSige,
        eta = .th$eta,
        gamma = .th$gamma,
        lambda = .lambda_v,
        Del = .th$Del,
        Gam = .th$Gam,
        inGam = .inGam,
        ltGam = .ltGam,
        nu = .nu_pl,
        mi = .mi_list[[ii]],
        Ci = .Ci_list[[ii]],
        K = .K,
        nsample = .nsamp_pl
      )
    }
    sum(ll_per_subj)
  }

  # Cholesky factor of the MLE's Γ; lower-tri (incl. diag) is what enters x0.
  Lmle <- t(chol(current_val$Gam))
  x0_internal <- c(as.vector(current_val$beta),
                   current_val$Sige[lower.tri(current_val$Sige, diag = TRUE)],
                   as.vector(current_val$eta),
                   as.vector(current_val$gamma),
                   as.vector(current_val$Del),
                   Lmle[lower.tri(Lmle, diag = TRUE)])
  # x0 reported to the user lives in Γ-space (lower-tri of Γ in the last block):
  x0 <- c(as.vector(current_val$beta),
          current_val$Sige[lower.tri(current_val$Sige, diag = TRUE)],
          as.vector(current_val$eta),
          as.vector(current_val$gamma),
          as.vector(current_val$Del),
          current_val$Gam[lower.tri(current_val$Gam, diag = TRUE)])

  # COMPETING-MODEL FLAG (opt-in, default off): which canonical blocks are FREE.
  # When a parameter is pinned (Del==0 for A, eta==0 for C) it must be EXCLUDED
  # from the PLFD perturbation vector (its information row/col is degenerate and
  # would make I_o singular / evaluate the log-lik off-constraint). The pinned
  # zeros are re-inserted inside the unpack before any likelihood evaluation.
  free_eta <- !isTRUE(fix_eta_zero)   # competitor C drops the K eta entries
  free_Del <- !isTRUE(fix_Del_zero)   # competitor A drops the K Del entries

  # Boolean keep-mask over the full internal layout (beta,Sige,eta,gamma,Del,L).
  # The eta block and Del block are dropped when pinned; everything else is kept.
  # This mask is ALSO valid for the reported x0 (Γ-space) because the first five
  # blocks have identical length/order; only the LAST block's contents differ
  # (L_tri vs Γ_tri) at identical indices.
  keep_mask <- rep(TRUE, length(x0_internal))
  off_eta <- beta_length + Sige_len
  off_Del <- beta_length + Sige_len + K + p_Z
  if (!free_eta) keep_mask[off_eta + seq_len(K)] <- FALSE
  if (!free_Del) keep_mask[off_Del + seq_len(K)] <- FALSE

  # Expand a FREE (reduced) vector back to the full internal layout, re-inserting
  # the pinned zeros (which live in x0_internal at their canonical positions).
  # Because expand_free overwrites only keep_mask positions, the pinned entries
  # stay frozen at exactly 0 during ALL finite-difference probes -- delta is
  # never added to them, so the constraint is honored at every probe.
  expand_free <- function(xf) { v <- x0_internal; v[keep_mask] <- xf; v }
  profile_obs_logl_free <- function(xf) profile_obs_logl(expand_free(xf))

  # Reduced (free-space) perturbation vector handed to the PLFD machinery.
  x0_internal_free <- x0_internal[keep_mask]

  if (ifvar) {
    delta_plfd <- 1 / sqrt(n) / plhc
    if (all(keep_mask)) {
      # Default path (no pinned params): byte-for-byte the original code.
      pl_res <- stiot_plfd_var(x0_internal, profile_obs_logl, delta = delta_plfd, verbose = verbose)
      Covmat_L <- pl_res$Covmat   # in (β, Σe, η, γ, Δ, L_tri) space
      I_o      <- pl_res$I_o      # likewise in L-space
      pl0      <- pl_res$pl0
      # Delta-method: map Covmat from L-space to Γ-space. The leading block is
      # the identity (parameters β,Σe,η,γ,Δ are shared); only the trailing
      # K(K+1)/2 Cholesky entries are transformed by J_LtoG.
      p_full <- length(x0_internal)
      J_full <- diag(p_full)
      g_idx <- (p_full - Gam_len + 1):p_full
      J_full[g_idx, g_idx] <- chol_to_cov_jac(Lmle)
      Covmat <- J_full %*% Covmat_L %*% t(J_full)
    } else {
      # COMPETING-MODEL FLAG (opt-in, default off): PLFD over the FREE coordinates
      # only. stiot_plfd_var is untouched -- it just sees a shorter parameter
      # vector. Covmat_L / I_o come back in REDUCED free-space (L-space for Gam).
      pl_res <- stiot_plfd_var(x0_internal_free, profile_obs_logl_free, delta = delta_plfd, verbose = verbose)
      Covmat_L <- pl_res$Covmat   # reduced, L-space
      I_o      <- pl_res$I_o      # reduced
      pl0      <- pl_res$pl0
      # Delta-method in REDUCED space. Gam is always free, so its Cholesky block
      # is the LAST Gam_len reduced indices.
      p_red <- length(x0_internal_free)
      J_full <- diag(p_red)
      g_idx <- (p_red - Gam_len + 1):p_red
      J_full[g_idx, g_idx] <- chol_to_cov_jac(Lmle)
      Covmat_red <- J_full %*% Covmat_L %*% t(J_full)   # reduced, Gam-space
      # Scatter the reduced covariance back into the full canonical layout; pinned
      # rows/cols stay 0 so the reported SE for a pinned eta/Del is 0 (it is a
      # fixed constraint, not estimated). keep_mask aligns position-for-position
      # with x0 (same first-five blocks; Gam block at identical indices).
      p_full_rep <- length(x0)
      Covmat <- matrix(0, p_full_rep, p_full_rep)
      Covmat[keep_mask, keep_mask] <- Covmat_red
      I_o_full <- matrix(0, p_full_rep, p_full_rep)
      I_o_full[keep_mask, keep_mask] <- I_o
      I_o <- I_o_full
    }
  } else {
    Covmat <- diag(length(x0))
    I_o    <- diag(length(x0))
    pl0    <- NA_real_
  }

  SE <- suppressWarnings(sqrt(diag(Covmat)))
  zscore <- x0 / SE

  zres <- list()
  zres$beta_z  <- matrix(zscore[seq_len(beta_length)], beta_dims[1], beta_dims[2])
  pos <- beta_length + Sige_len
  zres$eta_z   <- matrix(zscore[pos + seq_len(K)],   ncol = 1); pos <- pos + K
  zres$gamma_z <- matrix(zscore[pos + seq_len(p_Z)], ncol = 1); pos <- pos + p_Z
  zres$Del_z   <- zscore[pos + seq_len(K)]

  current_val$SE     <- SE
  current_val$zres   <- zres
  current_val$zscore <- zscore
  current_val$Covmat <- Covmat
  current_val$Information <- I_o
  current_val$pl_mle <- pl0
  current_val$x0     <- x0


  
  
  if (verbose>0) cat(format(Sys.time(), "%a %b %d %X %Y"),"Finished\n")
  
  if (!(ifboot)) {
    # Sample B, U, V
    nsample <- as.integer(nsample_logl)
    # COMPETING-MODEL FLAG (opt-in, default off): the observed-logl MC sampler
    # must draw V (and hence b) at the SAME large nu as the E-step under
    # gaussian_limit, so logl_obs / AIC / BIC describe the model we fit (V~=1),
    # not the heavy-tail one. Default path => nu_logl == current_val$nu.
    # (When fix_Del_zero=TRUE, current_val$Del is already 0, so b_sam's skew term
    # abs(U_sam)*current_val$Del collapses automatically -- no edit needed.)
    nu_logl <- if (isTRUE(gaussian_limit)) nu_sampler else current_val$nu
    V_sam <- rgamma(nsample,shape=nu_logl/2,scale=2/nu_logl)
    U_sam <- rnorm(nsample,mean=0,sd=1/sqrt(V_sam))
    b_raw <- matrix(rnorm(nsample*K,mean=0,sd=1),ncol=K)
    # Model prior: b = Del*(cfval + |W|) + Gam^{1/2} z / sqrt(V), W ~ N(0, 1/V)
    # (U in the Gibbs sampler is truncated below at cfval, i.e. U = cfval + |W|).
    # cfval must match the E-step: the large-nu clamp under gaussian_limit,
    # cfvalfun(nu) otherwise.
    cf_logl <- if (isTRUE(gaussian_limit)) -sqrt(2/pi) else cfvalfun(current_val$nu)
    b_sam <- (b_raw %*% expm::sqrtm(current_val$Gam)) / sqrt(V_sam) +
      outer(cf_logl + abs(U_sam), as.vector(current_val$Del))

    logl_obs_all <- foreach(ii=1:n,.combine=c) %dopar% {
      logl_one_observe_c(t(b_sam),Y = t(Y_split[[ii]]),
                         X = t(X_split[[ii]]),
                         Z = t(t(Z[ii, ])),
                         Time = Time[ID == ID_uni[ii]],
                         beta = current_val$beta,
                         Sige = current_val$Sige,
                         inSige = solve(current_val$Sige),
                         ltSige = log(det(current_val$Sige)),
                         eta = current_val$eta,
                         gamma = current_val$gamma,
                         lambda = current_val$lambda,
                         mi = mi_list[[ii]],
                         Ci = Ci_list[[ii]],
                         K = K,
                         nsample = nsample)
    }
    logl_obs <- sum(logl_obs_all)

    # COMPETING-MODEL FLAG (opt-in, default off): reduced free-parameter count for
    # the AIC/BIC penalty. Pinned blocks (Del for A, eta for C) and the tail dof
    # (nu, for the gaussian_limit competitors A & B) are subtracted from the full
    # count so model selection penalises each competitor by its TRUE dof. The full
    # model counts +1 for nu by the established convention (nu is held fixed at
    # nu_value and selected externally by CV, but is still charged a dof); the
    # gaussian_limit competitors free no tail at all, so they drop that dof.
    # Default path (all flags off) reproduces the original count byte-for-byte.
    n_beta  <- prod(dim(current_val$beta)); n_Sige <- K*(K+1)/2; n_eta <- K
    n_gamma <- prod(dim(current_val$gamma)); n_Del <- K; n_Gam <- K*(K+1)/2; n_nu <- 1
    num_para <- n_beta + n_Sige + n_eta + n_gamma + n_Del + n_Gam + n_nu  # full
    if (isTRUE(fix_Del_zero))   num_para <- num_para - n_Del   # A drops Del
    if (isTRUE(fix_eta_zero))   num_para <- num_para - n_eta   # C drops eta
    if (isTRUE(gaussian_limit)) num_para <- num_para - n_nu    # A & B drop tail nu

    BIC <- -2*logl_obs + num_para*log(n)
    AIC <- -2*logl_obs + num_para*2
    
    current_val$logl_obs <- logl_obs
    current_val$BIC <- BIC
    current_val$AIC <- AIC
  } else {
    current_val$logl_obs <- NA
    current_val$BIC <- NA
    current_val$AIC <- NA
  }
  
  
  current_val$posteriorE_raw <- posteriorE_raw
  # Save final-iteration moments and b_draws (parallel branch only) so
  # downstream variance estimators (BHHH etc.) can read them directly without
  # rebuilding from raw draws.
  if (exists("moments", inherits = FALSE)) current_val$moments <- moments
  if (exists("b_draws", inherits = FALSE)) current_val$b_draws <- b_draws

  # Cluster-robust SE for beta (cheap; needs only Y, X, ID, beta_hat). This is
  # the RECOMMENDED SE for coefficients on subject-constant covariates (incl.
  # the intercept), which the model-based SEs under-cover -- see
  # beta_cluster_robust_se(). `beta_const_cols` flags which columns are
  # subject-constant; `SE_beta_recommended` uses cluster-robust for those and
  # the model-based SE for within-subject columns.
  current_val$SE_beta_cr    <- beta_cluster_robust_se(Y, X, ID, current_val$beta)
  current_val$beta_const_cols <- which_subject_constant(X, ID)
  if (ifvar) {   # model-based SE is meaningful only when the variance step ran
    SE_beta_model <- matrix(current_val$SE[seq_len(beta_length)], beta_dims[1], beta_dims[2])
    SE_beta_rec <- SE_beta_model
    SE_beta_rec[, current_val$beta_const_cols] <- current_val$SE_beta_cr[, current_val$beta_const_cols]
    current_val$SE_beta_recommended <- SE_beta_rec
  }

  # COMPETING-MODEL FLAG (opt-in, default off): record which competitor switches
  # were active so the simulation harness can label the fit without inferring it
  # from the (possibly all-zero) Del/eta. On the default path this is an all-FALSE
  # list (purely additive; does not change any estimate).
  current_val$competitor_flags <- list(fix_Del_zero = isTRUE(fix_Del_zero),
                                       gaussian_limit = isTRUE(gaussian_limit),
                                       nu_sampler = nu_sampler,
                                       fix_eta_zero = isTRUE(fix_eta_zero))

  return(current_val)

}
