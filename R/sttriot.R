#' Summarize MCMC results for Skew-T with trasnformation
#'
#' Summarize MCMC results
#' @param para_sample
#' @param eta 
#' @return a list of important poster expecation
#' @examples 
#' @export
MCsum_tr_fun <- function(para_sample,eta){
  K <- dim(para_sample)[2]-2
  bb <- para_sample[,1:K]
  VV <- para_sample[,K+1]
  #VV <- exp(para_sample[,4])
  UU <- para_sample[,K+2]
  xi <- para_sample[,K+3]
  
  Nm <- dim(bb)[1]
  
  Eb <- colMeans(bb)
  Ebb <- (t(bb) %*% bb)/Nm
  
  Eexpb_eta <- mean(exp(bb %*% eta))
  Eb_expb_eta <- colMeans(bb * as.vector(exp(bb %*% eta)))
  
  bb_temp <- bb * sqrt(as.vector(exp(bb %*% eta)))
  Ebb_expb_eta <-  (t(bb_temp) %*% bb_temp)/Nm
  
  EVUB <- colMeans(bb*abs(UU)*VV)
  #EVU2 <- colMeans(bb*UU^2)
  EVU2 <- mean(VV*UU^2)
  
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
    EVU2 = EVU2, # E[b U^2] E[V U^2] 1*1
    EVbb = EVbb, # E[V b b^{T}] K x K
    ElogV = ElogV, # E[Log(V)] scalar
    EV = EV, # E[V] scalar
    EU=EU # E[U] scalar
  )
}
#' STIOT main function wioth transformation
#'
#' STIOT main function
#' @param para_sample
#' @param eta 
#' @return a list of important poster expecation
#' @examples 
#' @export
stiot_tr_est <- function(ID,Y,X,Z,Time,censor,nbatch=1000,reltol=1e-3,ifpar = T,verbose = 1,ifboot=FALSE, paracl = NULL,NRmaxiter = 1000, pfreltol=1e-4,Del_init=NULL,nu_init=NULL) {
  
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
  
  current_val <- stiot_est_init(ID,Y,X[,-1],Z,Time)
  
  if (!is.null(Del_init)) current_val$Del <- Del_init
  if (!is.null(nu_init)) current_val$nu <- nu_init
  
  
  old_val <- current_val
  current_lat <- c(rep(0,K),1,1)
  
  #T_CI_ind_mat <- outer(current_val$lambda[,1],Ci_list,"<=")
  TC_mat <- outer(Time,Ci_list,"<=")
  
  ID_uni <- unique(ID)
  n <- length(ID_uni)
  
  XtX <- t(X) %*% X
  YX <- t(Y) %*% X
  
  XtX_inv <- solve(XtX)
  #browser()
  beta_base <- YX %*% XtX_inv
  
  X_split <- split(as.data.frame(X) , ID)
  
  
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
  
  lambda_temp_numerator <- {.tt <- table(Time_train); as.vector(.tt[order(as.numeric(names(.tt)))])}#rowSums(outer(current_val$lambda[,1],Time,"=="))
  gc()
  # Initial parallel – future/doFuture backend
  if (ifpar) {
    doFuture::registerDoFuture()
    if (is.null(paracl)) {
      future::plan(future::multicore, workers = max(1L, parallel::detectCores() - 2L))
      on.exit(future::plan(future::sequential), add = TRUE)
    }
  }
  # Pre-compute per-subject time index once
  Time_split <- split(Time, ID)
  
  # Iteration starts
  
  for (iter in 1:1000) {
    
    
    
    if (ifpar) {
      
      
      
      posteriorE_raw <- foreach (ii=1:n) %dopar% {
        #cli_progress_update()
        # paramcmc <- metrop(function(xx) lat_post(xx,ii),current_lat,nbatch=nbatch,blen=1,scale=1)
        # MCsum_fun(paramcmc$batch,current_val$eta)
        # tres <- MHMC(
        #   Y = t(Y_split[[ii]]),
        #   X = t(X_split[[ii]]),
        #   Z = t(t(Z[ii, ])),
        #   Time = Time[ID == ID_uni[ii]],
        #   beta = current_val$beta,
        #   Sige = current_val$Sige,
        #   eta = current_val$eta,
        #   gamma = current_val$gamma,
        #   lambda = current_val$lambda,
        #   Del = current_val$Del,
        #   Gam = current_val$Gam,
        #   nu = current_val$nu,
        #   mi = mi_list[[ii]],
        #   Ci = Ci_list[[ii]],
        #   K = K,
        #   nbatch = nbatch,
        #   initval = current_lat,
        #   scale =3
        # )
        
        tres <- Gibbs(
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
          nu = current_val$nu,
          mi = mi_list[[ii]],
          Ci = Ci_list[[ii]],
          cumHaz = sum(current_val$lambda[current_val$lambda[,1]<Ci_list[[ii]],2]),
          K = K,
          nbatch = nbatch,
          initval = current_lat,
          scale = 1
        )
        
        tres <- tres[round(nbatch*0.2):nbatch,]
        
        # tryidx <- TRUE
        # while (tryidx) {
        #   tres <- tryCatch( Gibbs(
        #     Y = t(Y_split[[ii]]),
        #     X = t(X_split[[ii]]),
        #     Z = t(t(Z[ii, ])),
        #     Time = Time[ID == ID_uni[ii]],
        #     beta = current_val$beta,
        #     Sige = current_val$Sige,
        #     eta = current_val$eta,
        #     gamma = current_val$gamma,
        #     lambda = current_val$lambda,
        #     Del = current_val$Del,
        #     Gam = current_val$Gam,
        #     nu = current_val$nu,
        #     mi = mi_list[[ii]],
        #     Ci = Ci_list[[ii]],
        #     cumHaz = sum(current_val$lambda[current_val$lambda[,1]<Ci_list[[ii]],2]),
        #     K = K,
        #     nbatch = nbatch,
        #     initval = current_lat,
        #     scale = 1
        #   ), error = function(e) print(e))
        # 
        #   tryidx <- inherits(tres,"error")
        #   if (tryidx) print(tryidx)
        # }
        
        
        
        
        tres
      }
      
      posteriorE <- lapply(posteriorE_raw, function(tres) MCsum_fun(tres, current_val$eta))
      
    } else {
      
      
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
            nu = current_val$nu,
            mi = mi_list[[ii]],
            Ci = Ci_list[[ii]],
            cumHaz = sum(current_val$lambda[current_val$lambda[,1]<=Ci_list[[ii]],2]),
            K = K,
            nbatch = nbatch,
            initval = current_lat,
            scale = 1
          ))
      
      posteriorE <- lapply(posteriorE, function(xx) MCsum_fun(xx,current_val$eta))
      
      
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
    
    current_val$Sige <- Reduce("+", lapply(seq_len(n), function(ii) {
      Yres <- t(as.matrix(Y_split[[ii]]) - as.matrix(X_split[[ii]]) %*% t(current_val$beta)) - posteriorE[[ii]]$Eb
      Yres %*% t(Yres) - mi_list[[ii]] * posteriorE[[ii]]$Eb %*% t(posteriorE[[ii]]$Eb) + mi_list[[ii]] * posteriorE[[ii]]$Ebb
    })) / sum(mi_list)

    # update gamma and eta
    lambda_temp_den <- vector(mode="numeric", length=length(current_val$lambda[,1]))

    for (iiii in 1:NRmaxiter) {
      expZgamma  <- exp(as.matrix(Z) %*% current_val$gamma)
      eta_cur    <- current_val$eta
      # Single parallel pass: compute Eexpb_eta, Eb_expb_eta, Ebb_expb_eta together
      Eb_Ebb_stack <- foreach (tres = posteriorE_raw, .combine=rbind) %dopar% {
        bb <- tres[,1:K]
        Nm <- dim(bb)[1]
        exp_bb_eta    <- as.vector(exp(bb %*% eta_cur))
        Eexpb_eta     <- mean(exp_bb_eta)
        Eb_expb_eta   <- colMeans(bb * exp_bb_eta)
        bb_temp       <- bb * sqrt(exp_bb_eta)
        Ebb_expb_eta  <- as.vector((t(bb_temp) %*% bb_temp) / Nm)
        c(Eexpb_eta, Eb_expb_eta, Ebb_expb_eta)
      }
      Eexpb_eta_stack    <- Eb_Ebb_stack[, 1]
      Eb_expb_eta_stack  <- Eb_Ebb_stack[, 2:(K+1)]
      Ebb_expb_eta_stack <- Eb_Ebb_stack[, (K+2):(K+1+K*K)]
      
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
      
      S2_t_4_s <- colSums((TC_mat %*% (Ebb_expb_eta_stack * expZgamma))/S0_t)
      
      S2_t_4_sm <- matrix(S2_t_4_s,nrow=K)
      
      Zbar <- S1_t/as.vector(S0_t)
      U <- mi_list %*% cbind(Z,Eb_stack) - colSums(Zbar)
      
      S2_d_0 <- rbind(cbind(S2_t_1_sm,t(S2_t_2_sm)),cbind(S2_t_2_sm,S2_t_4_sm))
      
      U_dot <- t(Zbar) %*% Zbar - S2_d_0
      
      Ud <- drop(solve(U_dot) %*% t(U))
      
      #if(sum(is.na(Ud))>0) browser()
      
      current_val$gamma <- current_val$gamma - Ud[1:p_Z]
      current_val$eta <- current_val$eta - Ud[(p_Z+1):(K+p_Z)]
      
      if( sqrt(sum(Ud^2)) < 1e-3) break
      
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
    
    current_val$Del  <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVUB))/sum(sapply(posteriorE ,function(xx) xx$EVU2))
    #current_val$Del <- c(1,-1)
    # Update Gamma
    
    Gamma_1 <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVbb))
    Gamma_2 <- Reduce("+",lapply(posteriorE ,function(xx) xx$EVUB)) %*% t(current_val$Del)
    #Gamma_4 <- sum(sapply(posteriorE ,function(xx) xx$EVU2)) * current_val$Del %*% t(current_val$Del)
    
    #current_val$Gam <- (Gamma_1 - Gamma_2 - t(Gamma_2) + Gamma_4)/n
    current_val$Gam <- (Gamma_1 - Gamma_2 )/n
    #current_val$Gam <- matrix(c(1,0.1,0.1,1),ncol=2)
    
    # Update v
    
    SELogV <- sum(sapply(posteriorE ,function(xx) xx$ElogV)) #Reduce("+",lapply(posteriorE ,function(xx) xx$ElogV))
    SEV <- sum(sapply(posteriorE ,function(xx) xx$EV)) #Reduce("+",lapply(posteriorE ,function(xx) xx$EV))
    
    v_obj_fun <- function(nu) n * nu/2*log(nu/2) - n*lgamma(nu/2) + 
      (nu/2-1) * SELogV -nu/2*SEV
    
    v_obj_fun_d <- function(nu) (n+SELogV -SEV)/2+ 0.5*n*log(nu/2) - 0.5* n * pracma::psi(0,nu/2)
    #browser()
    #v_op <- optim(current_val$nu, function(xx) -v_obj_fun(xx),function(xx) -v_obj_fun_d(xx),method="L-BFGS-B",lower=0.001, upper=1000,control=list(trace=0))
    
    # optim(current_val$nu, function(xx) -v_obj_fun(xx),method="L-BFGS-B",lower=0.001, upper=1000,control=list(trace=0))
    
    v_op <- nloptr(x0 =  current_val$nu,
                   eval_f = function(x) -v_obj_fun(x),
                   eval_grad_f = function(x) -v_obj_fun_d(x),
                   lb = 1,
                   ub = Inf,
                   opts = list("algorithm" = "NLOPT_LD_MMA",
                               "xtol_rel" = 1.0e-8,
                               "print_level" = 0))
    
    # v_op <- optim(current_val$nu, function(xx) -v_obj_fun(exp(xx)),method="BFGS",control=list(trace=0))
    # v_op$par <- exp(v_op$par)
    
    print(v_op)
    
    #if (v_op$convergence != 0) browser()
    #if (v_op$convergence != 0) stop("The optimization for nu does not converges")
    
    
    #l1etaerr <- sum(abs(current_val$eta - old_val$eta))/sum(abs(old_val$eta))
    #l1etaerr <- sum(abs(current_val$eta - old_val$eta))
    #l1etaerr <- sum(abs(current_val$beta - old_val$beta))
    
    
    
    if (v_op$solution<1) {
      warning("The optimization for nu does not converges")
      print("The optimization for nu does not converges")
      #l1etaerr <- 0
    } else {
      current_val$nu <- v_op$solution
    }
    
    l1etaerr <- sum(c(abs(current_val$Del - old_val$Del),abs(current_val$nu - old_val$nu)))
    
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
    
    if (l1etaerr < reltol) break
    
    old_val <- current_val
    
    
  }
  #stopImplicitCluster()
  
  print("Point estimation finished")

  ## --- Variance estimation: PLFD (Xu, Hadjipantelis & Wang 2020, JSS 93(2), §3.1) -----
  ## I_o is approximated by the forward-difference Hessian of the profile log-lik
  ##   pl_n(θ) = max_{Λ_0} log L(θ, Λ_0 | O)
  ## with the baseline hazard Λ_0 profiled via a Breslow update that uses
  ## posterior moments of b frozen at the MLE.  Observed log-lik is evaluated by
  ## Monte Carlo (cv_subject_loglik_mc) with common random numbers per subject.

  if (verbose > 0) cat(format(Sys.time(), "%a %b %d %X %Y"), " Variance: PLFD start\n")

  pe_b_samples_tr <- lapply(posteriorE_raw, function(tres) tres[, 1:K, drop = FALSE])
  TC_unique_mat_tr <- outer(current_val$lambda[, 1], Ci_list, "<=")

  beta_dims_tr <- dim(current_val$beta)
  beta_length  <- prod(beta_dims_tr)
  Sige_len_tr  <- K * (K + 1) / 2
  Gam_len_tr   <- K * (K + 1) / 2

  # Γ via Cholesky: same reparam as in stiot_fnu_est — see comments there.
  unpack_theta_plfd_tr <- function(xx) {
    pos <- 0L
    beta_v <- matrix(xx[pos + seq_len(beta_length)], beta_dims_tr[1], beta_dims_tr[2])
    pos <- pos + beta_length
    Sige_v <- matrix(0, K, K)
    Sige_v[lower.tri(Sige_v, diag = TRUE)] <- xx[pos + seq_len(Sige_len_tr)]
    Sige_v <- Sige_v + t(Sige_v) - diag(diag(Sige_v))
    pos <- pos + Sige_len_tr
    eta_v   <- matrix(xx[pos + seq_len(K)],   ncol = 1); pos <- pos + K
    gamma_v <- matrix(xx[pos + seq_len(p_Z)], ncol = 1); pos <- pos + p_Z
    Del_v   <- xx[pos + seq_len(K)];                     pos <- pos + K
    L_v     <- matrix(0, K, K)
    L_v[lower.tri(L_v, diag = TRUE)] <- xx[pos + seq_len(Gam_len_tr)]
    Gam_v   <- L_v %*% t(L_v)
    list(beta = beta_v, Sige = Sige_v, eta = eta_v, gamma = gamma_v,
         Del = Del_v, Gam = Gam_v)
  }

  chol_to_cov_jac_tr <- function(Lmat) {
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

  nu_fixed_plfd_tr <- current_val$nu  # held fixed at MLE; no CI is produced for nu
  nsample_plfd_tr  <- 80000L
  mc_seed_plfd_tr  <- 1234567L

  profile_obs_logl_tr <- function(xx) {
    th <- unpack_theta_plfd_tr(xx)
    ev_S <- tryCatch(eigen(th$Sige, symmetric = TRUE, only.values = TRUE)$values,
                     error = function(e) NA_real_)
    ev_G <- tryCatch(eigen(th$Gam,  symmetric = TRUE, only.values = TRUE)$values,
                     error = function(e) NA_real_)
    if (any(!is.finite(ev_S)) || any(ev_S <= 0) ||
        any(!is.finite(ev_G)) || any(ev_G <= 0)) return(NA_real_)
    inSige_v <- solve(th$Sige); inGam_v <- solve(th$Gam)
    ltSige_v <- sum(log(ev_S)); ltGam_v <- sum(log(ev_G))

    Eexpb_eta_v <- vapply(pe_b_samples_tr, function(B) mean(exp(B %*% th$eta)), numeric(1))
    expZgamma_v <- as.vector(exp(as.matrix(Z) %*% th$gamma))
    S0_t_unique <- as.vector(TC_unique_mat_tr %*% (Eexpb_eta_v * expZgamma_v))
    lambda_v <- current_val$lambda
    lambda_v[, 2] <- lambda_temp_numerator / S0_t_unique
    if (any(!is.finite(lambda_v[, 2])) || any(lambda_v[, 2] <= 0)) return(NA_real_)

    # Re-bind enclosure variables locally so foreach auto-exports them to workers.
    .seed_pl   <- mc_seed_plfd_tr
    .nu_pl     <- nu_fixed_plfd_tr
    .nsamp_pl  <- nsample_plfd_tr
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

  Lmle_tr <- t(chol(current_val$Gam))
  x0_internal <- c(as.vector(current_val$beta),
                   current_val$Sige[lower.tri(current_val$Sige, diag = TRUE)],
                   as.vector(current_val$eta),
                   as.vector(current_val$gamma),
                   as.vector(current_val$Del),
                   Lmle_tr[lower.tri(Lmle_tr, diag = TRUE)])
  x0 <- c(as.vector(current_val$beta),
          current_val$Sige[lower.tri(current_val$Sige, diag = TRUE)],
          as.vector(current_val$eta),
          as.vector(current_val$gamma),
          as.vector(current_val$Del),
          current_val$Gam[lower.tri(current_val$Gam, diag = TRUE)])

  delta_plfd_tr <- 1 / sqrt(n) / 5
  pl_res <- stiot_plfd_var(x0_internal, profile_obs_logl_tr, delta = delta_plfd_tr, verbose = verbose)
  Covmat_L <- pl_res$Covmat
  I_o      <- pl_res$I_o

  p_full <- length(x0_internal)
  J_full <- diag(p_full)
  g_idx  <- (p_full - Gam_len_tr + 1):p_full
  J_full[g_idx, g_idx] <- chol_to_cov_jac_tr(Lmle_tr)
  Covmat <- J_full %*% Covmat_L %*% t(J_full)

  SE <- suppressWarnings(sqrt(diag(Covmat)))
  zscore <- x0 / SE

  zres <- list()
  zres$beta_z  <- matrix(zscore[seq_len(beta_length)], beta_dims_tr[1], beta_dims_tr[2])
  pos <- beta_length + Sige_len_tr
  zres$eta_z   <- matrix(zscore[pos + seq_len(K)],   ncol = 1); pos <- pos + K
  zres$gamma_z <- matrix(zscore[pos + seq_len(p_Z)], ncol = 1); pos <- pos + p_Z
  zres$Del_z   <- zscore[pos + seq_len(K)]

  current_val$SE     <- SE
  current_val$zres   <- zres
  current_val$zscore <- zscore
  current_val$Covmat <- Covmat
  current_val$Information <- I_o
  current_val$pl_mle <- pl_res$pl0
  current_val$x0     <- x0
  
  
  
  
  if (verbose>0) cat(format(Sys.time(), "%a %b %d %X %Y"),"Finished\n")
  
  if (!(ifboot)) {
    # Sample B, U, V
    nsample <- 2000
    V_sam <- rgamma(nsample,shape=current_val$nu/2,scale=2/current_val$nu)
    U_sam <- rnorm(nsample,mean=0,sd=1/sqrt(V_sam))
    b_raw <- matrix(rnorm(nsample*K,mean=0,sd=1),ncol=K)
    # Model prior: b = Del*(cfval + |W|) + Gam^{1/2} z / sqrt(V), W ~ N(0, 1/V)
    # (U in the Gibbs sampler is truncated below at cfval, i.e. U = cfval + |W|).
    cf_logl <- cfvalfun(current_val$nu)
    b_sam <- (b_raw %*% expm::sqrtm(current_val$Gam)) / sqrt(V_sam) +
      outer(cf_logl + abs(U_sam), as.vector(current_val$Del))
    
    logl_obs_all <- foreach(ii=1:n,.combine=c) %dopar% {
      logl_one_observe_c(t(b_sam),Y = t(Y_split[[ii]]),
                         X = t(X_split[[ii]]),
                         Z = t(t(Z[ii, ])),
                         Time = Time_split[[ii]],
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
    
    num_para <- (prod(dim(current_val$beta))+ K*(K+1)/2 + K+prod(dim(current_val$gamma))+K+K*(K+1)/2+1)
    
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
  
  return(current_val)
  
}