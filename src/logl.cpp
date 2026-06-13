#include <RcppArmadillo.h>
#include <cmath>
#include <limits>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

// [[Rcpp::export]]
double rtruncnorm_sample(double mu, double sigma, double a) {
  const double a_star = (a - mu) / sigma;
  double z;
  const double thresh = 2.0;

  if (a_star < thresh) {
    const double p_a = R::pnorm(a_star, 0.0, 1.0, 1, 0);
    const double u_star = p_a + R::runif(0.0, 1.0) * (1.0 - p_a);
    z = R::qnorm(u_star, 0.0, 1.0, 1, 0);
  } else {
    const double alpha = (a_star + std::sqrt(a_star * a_star + 4.0)) / 2.0;
    do {
      const double y = -std::log(R::runif(0.0, 1.0)) / alpha;
      z = a_star + y;
    } while (R::runif(0.0, 1.0) > std::exp(-0.5 * (z - alpha) * (z - alpha)));
  }
  return mu + sigma * z;
}


// [[Rcpp::export]]
double logl_one_c(const arma::colvec& b, const double& U, const double& V,
                  const arma::mat& Y, const arma::mat& X,
                  const arma::colvec& Z, const arma::colvec& Time,
                  const arma::mat& beta,
                  const arma::mat& Sige,
                  const arma::mat& inSige,
                  const double& ltSige,
                  const arma::colvec& eta,
                  const arma::colvec& gamma,
                  const arma::mat& lambda,
                  const arma::colvec& Del,
                  const arma::mat& Gam,
                  const arma::mat& inGam,
                  const double& ltGam,
                  const double& nu,
                  const unsigned int& mi,
                  const double& Ci,
                  const unsigned int& K) {
  if (V <= 0.0) return -1e10;

  arma::mat mu = Y - beta * X;
  mu.each_col() -= b;

  const arma::mat temp1 = mu.t() * inSige * mu * 0.5;
  double C1 = -arma::sum(temp1.diag()) - (double)mi * 0.5 * ltSige;

  const double rtmu = arma::as_scalar(eta.t() * b + gamma.t() * Z);

  // log-hazard contributions at event times (sorted restart O(mi+tn))
  const arma::uword tn = lambda.n_rows;
  double C2 = 0.0;
  arma::uword jidx = 0;
  for (unsigned int i = 0; i < mi; i++) {
    for (arma::uword j = jidx; j < tn; j++) {
      if (std::fabs(Time(i) - lambda(j, 0)) < 1e-5) {
        C2 += std::log(lambda(j, 1));
        jidx = j + 1;
        break;
      }
    }
  }
  double cumhaz = 0.0;
  for (arma::uword j = 0; j < tn; j++) {
    if (lambda(j, 0) <= Ci) cumhaz += lambda(j, 1);
  }
  C2 += (double)mi * rtmu - cumhaz * std::exp(rtmu);

  const arma::colvec bmu  = b - std::fabs(U) * Del;
  const double C3 = -0.5 * ltGam + 0.5 * (double)K * std::log(V)
                    - V * 0.5 * arma::as_scalar(bmu.t() * inGam * bmu);
  const double C4 = nu * 0.5 * std::log(nu * 0.5) - std::lgamma(nu * 0.5)
                    + (nu * 0.5 - 1.0) * std::log(V) - nu * 0.5 * V;
  const double C5 = 0.5 * std::log(V) - U * U * 0.5 * V;

  return C1 + C2 + C3 + C4 + C5;
}

// [[Rcpp::export]]
double logl_one_post_c(const arma::colvec& Eb,
                       const arma::mat& Ebb,
                       const double& Eexpb_eta,
                       const double& ElogV,
                       const double& EV,
                       const arma::colvec& EVUB,
                       const double& EVU2,
                       const arma::mat& EVbb,
                  const arma::mat& Y, const arma::mat& X,
                  const arma::colvec& Z, const arma::colvec& Time,
                  const arma::mat& beta,
                  const arma::mat& inSige,
                  const double& ltSige,
                  const arma::colvec& eta,
                  const arma::colvec& gamma,
                  const arma::mat& lambda,
                  const arma::colvec& Del,
                  const arma::mat& inGam,
                  const double& ltGam,
                  const double& nu,
                  const unsigned int& mi,
                  const double& Ci,
                  const unsigned int& K) {
  arma::mat mu = Y - beta * X;
  mu.each_col() -= Eb;

  const arma::mat temp1 = mu.t() * inSige * mu * 0.5;
  double C1 = -arma::sum(temp1.diag()) - (double)mi * 0.5 * ltSige;
  C1 -= (double)mi * arma::trace(inSige * (Ebb - Eb * Eb.t())) * 0.5;

  const double rtmu = arma::as_scalar(eta.t() * Eb + gamma.t() * Z);

  const arma::uword tn = lambda.n_rows;
  double C2 = 0.0;
  arma::uword jidx = 0;
  for (unsigned int i = 0; i < mi; i++) {
    for (arma::uword j = jidx; j < tn; j++) {
      if (std::fabs(Time(i) - lambda(j, 0)) < 1e-5) {
        C2 += std::log(lambda(j, 1));
        jidx = j + 1;
        break;
      }
    }
  }
  double cumhaz = 0.0;
  for (arma::uword j = 0; j < tn; j++) {
    if (lambda(j, 0) <= Ci) cumhaz += lambda(j, 1);
  }
  C2 += (double)mi * rtmu - cumhaz * std::exp(arma::as_scalar(gamma.t() * Z)) * Eexpb_eta;

  const double C3 = -0.5 * ltGam + 0.5 * (double)K * ElogV
                    - 0.5 * EVU2 * arma::as_scalar(Del.t() * inGam * Del)
                    + arma::as_scalar(Del.t() * inGam * EVUB)
                    - 0.5 * arma::trace(inGam * EVbb);
  const double C4 = nu * 0.5 * std::log(nu * 0.5) - std::lgamma(nu * 0.5)
                    + (nu * 0.5 - 1.0) * ElogV - nu * 0.5 * EV;
  const double C5 = 0.5 * ElogV - EVU2 * 0.5;

  return C1 + C2 + C3 + C4 + C5;
}




// [[Rcpp::export]]
arma::vec GESS_update(arma::vec& mu,
                      arma::mat& Sigma,
                      const arma::colvec& eta,
                      const unsigned int& mi,
                      const double& expgammaZ,
                      const double& cumhaz,
                      arma::vec& x) {
  arma::vec v = arma::mvnrnd(mu, Sigma);
  const double u = R::runif(0.0, 1.0);

  const double etax0   = arma::as_scalar(eta.t() * x);
  const double logL_old = (double)mi * etax0 - cumhaz * expgammaZ * std::exp(etax0);
  const double logy    = logL_old + std::log(u);

  double theta     = R::runif(0.0, 2.0 * M_PI);
  double theta_min = theta - 2.0 * M_PI;
  double theta_max = theta;

  // The slice loop only needs the scalar eta'newx (a linear function of
  // cos/sin theta); the K-vector newx is built once on exit. RNG call order
  // is unchanged.
  const double eta_xc = arma::dot(eta, x) - arma::dot(eta, mu);
  const double eta_vc = arma::dot(eta, v) - arma::dot(eta, mu);
  const double eta_mu = arma::dot(eta, mu);
  double ct = std::cos(theta), st = std::sin(theta);
  for (int i = 0; i < 10000; i++) {
    ct = std::cos(theta); st = std::sin(theta);
    const double etanx   = eta_xc * ct + eta_vc * st + eta_mu;
    const double logL_new = (double)mi * etanx - cumhaz * expgammaZ * std::exp(etanx);
    if (logL_new > logy) break;
    if (theta < 0.0) theta_min = theta; else theta_max = theta;
    theta = R::runif(theta_min, theta_max);
  }
  return (x - mu) * ct + (v - mu) * st + mu;
}

// [[Rcpp::export]]
arma::mat Gibbs(const arma::mat& Y, const arma::mat& X,
               const arma::colvec& Z, const arma::colvec& Time,
               const arma::mat& beta,
               const arma::mat& Sige,
               const arma::colvec& eta,
               const arma::colvec& gamma,
               const arma::mat& lambda,
               const arma::colvec& Del,
               const arma::mat& Gam,
               const double& nu,
               const unsigned int& mi,
               const double& Ci,
               const double& cumHaz,
               const double& cfval,
               const unsigned int& K,
               const unsigned long int nbatch,
               const arma::colvec initval,
               const double scale,
               const int verbose) {

  // --- Pre-compute quantities invariant across all Gibbs samples ---
  const arma::mat inSige  = arma::inv_sympd(Sige);
  const double    ltSige  = arma::log_det_sympd(Sige);
  const arma::mat inGam   = arma::inv_sympd(Gam);
  const double    ltGam   = arma::log_det_sympd(Gam);

  const arma::mat mi_inSige = (double)mi * inSige;      // constant across loop
  const arma::vec inGam_Del = inGam * Del;               // K×1, constant
  const double expgammaZ    = std::exp(arma::as_scalar(gamma.t() * Z));
  const double DelGamqrp1   = arma::as_scalar(Del.t() * inGam_Del) + 1.0;

  // vshape is constant: nu/2 + 1 + (K-1)/2
  const double vshape = nu / 2.0 + 1.0 + ((double)K - 1.0) / 2.0;

  // Base numerator for b posterior: inSige * rowSums(Y - beta*X)
  const arma::vec mu_base = inSige * arma::sum(Y - beta * X, 1);

  arma::mat res(K + 2, nbatch, arma::fill::zeros);

  arma::colvec cb = initval.subvec(0, K - 1);
  double cV = initval(K);
  double cU = initval(K + 1);

  for (unsigned long int i = 0; i < nbatch; i++) {

    // --- Update V ---
    const arma::colvec bdiff = cb - cU * Del;
    const double vscale = 2.0 / (arma::as_scalar(bdiff.t() * inGam * bdiff)
                                 + nu + (cU - cfval) * (cU - cfval));
    cV = R::rgamma(vshape, vscale);
    if (cV <= 0.0 || std::isnan(cV)) stop("'V' must be a positive value.");

    // --- Update U (truncated normal, lower bound cfval) ---
    const double trn_mean = (arma::as_scalar(inGam_Del.t() * cb) + cfval) / DelGamqrp1;
    const double trn_sd   = std::sqrt(1.0 / (DelGamqrp1 * cV));
    cU = rtruncnorm_sample(trn_mean, trn_sd, cfval);
    if (cU < cfval || std::isnan(cU) || std::isinf(cU)) stop("'U' must be larger than cfval.");

    // --- Update b (Gaussian posterior, then GESS slice step) ---
    // Posterior precision: mi*inSige + cV*inGam
    // Posterior mean:      cov_post * (mu_base + cV*cU*inGam*Del)
    arma::mat bmG_cov  = mi_inSige + cV * inGam;
    bmG_cov = arma::inv_sympd(bmG_cov);
    arma::vec bmG_mean = bmG_cov * (mu_base + cV * cU * inGam_Del);

    if (bmG_cov.has_nan()) stop("Posterior covariance has NaN.");

    cb = GESS_update(bmG_mean, bmG_cov, eta, mi, expgammaZ, cumHaz, cb);
    if (cb.has_nan()) stop("Random effect sample has NaN.");

    res.col(i).subvec(0, K - 1) = cb;
    res(K,     i) = cV;
    res(K + 1, i) = cU;
  }

  return res.t();
}



// [[Rcpp::export]]
double logl_one_integrand_c(const arma::colvec& b,
                  const arma::mat& Y, const arma::mat& X,
                  const arma::colvec& Z, const arma::colvec& Time,
                  const arma::mat& beta,
                  const arma::mat& Sige,
                  const arma::mat& inSige,
                  const double& ltSige,
                  const arma::colvec& eta,
                  const arma::colvec& gamma,
                  const arma::mat& lambda,
                  const unsigned int& mi,
                  const double& Ci,
                  const unsigned int& K) {
  arma::mat mu = Y - beta * X;
  mu.each_col() -= b;

  const arma::mat temp1 = mu.t() * inSige * mu * 0.5;
  double C1 = -arma::sum(temp1.diag()) - (double)mi * 0.5 * ltSige;

  const double rtmu = arma::as_scalar(eta.t() * b + gamma.t() * Z);
  const arma::uword tn = lambda.n_rows;

  // O(mi + tn) sorted restart instead of O(mi * tn)
  double C2 = 0.0;
  arma::uword jidx = 0;
  for (unsigned int i = 0; i < mi; i++) {
    for (arma::uword j = jidx; j < tn; j++) {
      if (std::fabs(Time(i) - lambda(j, 0)) < 1e-5) {
        C2 += std::log(lambda(j, 1));
        jidx = j + 1;
        break;
      }
    }
  }
  double cumhaz = 0.0;
  for (arma::uword j = 0; j < tn; j++) {
    if (lambda(j, 0) <= Ci) cumhaz += lambda(j, 1);
  }
  C2 += (double)mi * rtmu - cumhaz * std::exp(rtmu);

  return C1 + C2;
}

// Monte-Carlo observed (marginal) log-likelihood for one subject:
// log (1/nsample) * sum_s f(Y_i, T_i | b_s) over prior draws b_s (K x nsample).
// Includes the Gaussian normalising constant so logl_obs / AIC / BIC are on the
// absolute scale (logl_one_integrand_c drops it because only ratios matter there).
// [[Rcpp::export]]
double logl_one_observe_c(const arma::mat& b,
                          const arma::mat& Y, const arma::mat& X,
                          const arma::colvec& Z, const arma::colvec& Time,
                          const arma::mat& beta,
                          const arma::mat& Sige,
                          const arma::mat& inSige,
                          const double& ltSige,
                          const arma::colvec& eta,
                          const arma::colvec& gamma,
                          const arma::mat& lambda,
                          const unsigned int& mi,
                          const double& Ci,
                          const unsigned int& K,
                          const unsigned int& nsample) {
  (void)Sige;
  const arma::mat mu_base = Y - beta * X;
  const arma::uword tn = lambda.n_rows;

  double log_lambda_sum = 0.0;
  arma::uword jidx = 0;
  for (unsigned int i = 0; i < mi; i++) {
    for (arma::uword j = jidx; j < tn; j++) {
      if (std::fabs(Time(i) - lambda(j, 0)) < 1e-5) {
        log_lambda_sum += std::log(lambda(j, 1));
        jidx = j + 1;
        break;
      }
    }
  }
  double cumhaz = 0.0;
  for (arma::uword j = 0; j < tn; j++) {
    if (lambda(j, 0) <= Ci) cumhaz += lambda(j, 1);
  }

  const double gam_Z = arma::as_scalar(gamma.t() * Z);
  const double cnst = -0.5 * static_cast<double>(K) * static_cast<double>(mi) * std::log(2.0 * M_PI)
    - 0.5 * static_cast<double>(mi) * ltSige + log_lambda_sum;

  double max_logl = -std::numeric_limits<double>::infinity();
  double sum_exp = 0.0;
  for (unsigned int s = 0; s < nsample; s++) {
    arma::mat mu = mu_base;
    mu.each_col() -= b.col(s);
    const arma::mat temp1 = mu.t() * inSige * mu * 0.5;
    const double rtmu = arma::as_scalar(eta.t() * b.col(s)) + gam_Z;
    const double logl = cnst - arma::sum(temp1.diag())
      + static_cast<double>(mi) * rtmu - cumhaz * std::exp(rtmu);
    if (logl > max_logl) {
      sum_exp = (std::isfinite(max_logl) ? sum_exp * std::exp(max_logl - logl) : 0.0) + 1.0;
      max_logl = logl;
    } else {
      sum_exp += std::exp(logl - max_logl);
    }
  }
  return max_logl + std::log(sum_exp / static_cast<double>(nsample));
}

// [[Rcpp::export]]
double logl_one_obs_c(const arma::colvec& b,
                      const double& V,
                      const double& U,
                      const arma::mat& Y, const arma::mat& X,
                      const arma::colvec& Z, const arma::colvec& Time,
                      const arma::mat& beta,
                      const arma::mat& inSige,
                      const double& ltSige,
                      const arma::colvec& eta,
                      const arma::colvec& gamma,
                      const arma::mat& lambda,
                      const arma::colvec& Del,
                      const arma::mat& inGam,
                      const double& ltGam,
                      const double& nu,
                      const unsigned int& mi,
                      const double& Ci,
                      const unsigned int& K) {
  arma::mat mu = Y - beta * X;
  mu.each_col() -= b;

  const arma::mat temp1 = mu.t() * inSige * mu * 0.5;
  double C1 = -arma::sum(temp1.diag()) - (double)mi * 0.5 * ltSige;

  const double rtmu = arma::as_scalar(eta.t() * b + gamma.t() * Z);

  const arma::uword tn = lambda.n_rows;
  double C2 = 0.0;
  arma::uword jidx = 0;
  for (unsigned int i = 0; i < mi; i++) {
    for (arma::uword j = jidx; j < tn; j++) {
      if (std::fabs(Time(i) - lambda(j, 0)) < 1e-5) {
        C2 += std::log(lambda(j, 1));
        jidx = j + 1;
        break;
      }
    }
  }
  double cumhaz = 0.0;
  for (arma::uword j = 0; j < tn; j++) {
    if (lambda(j, 0) <= Ci) cumhaz += lambda(j, 1);
  }
  C2 += (double)mi * rtmu - cumhaz * std::exp(rtmu);

  const double C3 = -0.5 * ltGam + 0.5 * (double)K * std::log(V)
                    - 0.5 * V * U * U * arma::as_scalar(Del.t() * inGam * Del)
                    + arma::as_scalar(Del.t() * inGam * (V * U * b))
                    - 0.5 * V * arma::trace(inGam * b * b.t());
  const double C4 = nu * 0.5 * std::log(nu * 0.5) - std::lgamma(nu * 0.5)
                    + (nu * 0.5 - 1.0) * std::log(V) - nu * 0.5 * V;
  const double C5 = 0.5 * std::log(V) - V * U * U * 0.5;

  return C1 + C2 + C3 + C4 + C5;
}

// [[Rcpp::export]]
double cv_subject_loglik_mc(const arma::mat& Y,
                            const arma::mat& X,
                            const arma::colvec& Z,
                            const arma::colvec& Time,
                            const arma::mat& beta,
                            const arma::mat& inSige,
                            const double& ltSige,
                            const arma::colvec& eta,
                            const arma::colvec& gamma,
                            const arma::mat& lambda,
                            const arma::colvec& Del,
                            const arma::mat& Gam,
                            const arma::mat& inGam,
                            const double& ltGam,
                            const double& nu,
                            const unsigned int& mi,
                            const double& Ci,
                            const unsigned int& K,
                            const unsigned int& nsample) {
  const arma::mat mu_base = Y - beta * X;
  const arma::uword tn = lambda.n_rows;
  double log_lambda_sum = 0.0;
  arma::uword jidx = 0;
  for (unsigned int i = 0; i < mi; i++) {
    for (arma::uword j = jidx; j < tn; j++) {
      if (std::fabs(Time(i) - lambda(j, 0)) < 1e-5) {
        log_lambda_sum += std::log(lambda(j, 1));
        jidx = j + 1;
        break;
      }
    }
  }

  double cumhaz = 0.0;
  for (arma::uword j = 0; j < tn; j++) {
    if (lambda(j, 0) <= Ci) cumhaz += lambda(j, 1);
  }

  arma::mat chol_Gam;
  bool chol_ok = arma::chol(chol_Gam, Gam, "lower");
  if (!chol_ok) {
    chol_Gam = arma::sqrtmat_sympd(Gam);
  }

  const double Del_inGam_Del = arma::as_scalar(Del.t() * inGam * Del);
  const arma::rowvec Del_inGam = Del.t() * inGam;
  const double nu_half = 0.5 * nu;
  const double c4_const = nu_half * std::log(nu_half) - std::lgamma(nu_half);

  double max_logl = -std::numeric_limits<double>::infinity();
  double sum_exp = 0.0;

  for (unsigned int j = 0; j < nsample; j++) {
    const double V = R::rgamma(nu_half, 2.0 / nu);
    const double U = R::rnorm(0.0, 1.0 / std::sqrt(V));
    const arma::colvec z = arma::randn<arma::colvec>(K);
    const arma::colvec b = std::abs(U) * Del + (chol_Gam * z) / std::sqrt(V);

    arma::mat mu = mu_base;
    mu.each_col() -= b;
    const arma::mat temp1 = mu.t() * inSige * mu * 0.5;
    const double C1 = -arma::sum(temp1.diag()) - static_cast<double>(mi) * 0.5 * ltSige;

    const double rtmu = arma::as_scalar(eta.t() * b + gamma.t() * Z);
    const double C2 = log_lambda_sum + static_cast<double>(mi) * rtmu - cumhaz * std::exp(rtmu);

    const double b_inGam_b = arma::as_scalar(b.t() * inGam * b);
    const double Del_inGam_b = arma::as_scalar(Del_inGam * b);
    const double logV = std::log(V);
    const double C3 = -0.5 * ltGam + 0.5 * static_cast<double>(K) * logV
      - 0.5 * V * U * U * Del_inGam_Del + V * U * Del_inGam_b - 0.5 * V * b_inGam_b;
    const double C4 = c4_const + (nu_half - 1.0) * logV - nu_half * V;
    const double C5 = 0.5 * logV - 0.5 * V * U * U;
    const double logl = C1 + C2 + C3 + C4 + C5;

    if (logl > max_logl) {
      sum_exp = (std::isfinite(max_logl) ? sum_exp * std::exp(max_logl - logl) : 0.0) + 1.0;
      max_logl = logl;
    } else {
      sum_exp += std::exp(logl - max_logl);
    }
  }

  return max_logl + std::log(sum_exp / static_cast<double>(nsample));
}


// -----------------------------------------------------------------------------
// Thread-safe Gibbs sampler that returns posterior moments (not raw draws).
// Eliminates R-side foreach %dopar% overhead and ~3 GB serialization per E-step
// at n=5000 nbatch=20000. Uses one std::mt19937 per OpenMP thread.
// -----------------------------------------------------------------------------

// Thread-safe truncated normal sampler with lower bound a.
static inline double rtn_std(double mu, double sigma, double a,
                              std::mt19937& gen) {
  static thread_local std::uniform_real_distribution<double> U01(0.0, 1.0);
  const double a_star = (a - mu) / sigma;
  double z;
  const double thresh = 2.0;
  if (a_star < thresh) {
    // Inverse-CDF method. R::pnorm/qnorm are pure functions on finite inputs.
    const double p_a = R::pnorm(a_star, 0.0, 1.0, 1, 0);
    const double u_star = p_a + U01(gen) * (1.0 - p_a);
    z = R::qnorm(u_star, 0.0, 1.0, 1, 0);
  } else {
    const double alpha = (a_star + std::sqrt(a_star * a_star + 4.0)) / 2.0;
    do {
      const double y = -std::log(U01(gen)) / alpha;
      z = a_star + y;
    } while (U01(gen) > std::exp(-0.5 * (z - alpha) * (z - alpha)));
  }
  return mu + sigma * z;
}

// Thread-safe elliptical-slice update mirroring GESS_update.
// The slice rejection loop only needs the SCALAR eta'newx, which is
//   eta'(x-mu) cos(theta) + eta'(v-mu) sin(theta) + eta'mu,
// so the K-vector newx is materialised once on exit instead of per rejection.
// RNG draw order is identical to the original implementation.
static inline arma::vec gess_std(arma::vec& mu, arma::mat& Sigma,
                                 const arma::vec& eta, unsigned int mi,
                                 double expgammaZ, double cumhaz,
                                 arma::vec& x, std::mt19937& gen) {
  std::uniform_real_distribution<double> U01(0.0, 1.0);
  std::normal_distribution<double> N01(0.0, 1.0);
  const arma::uword K = mu.n_elem;
  arma::mat L;
  if (!arma::chol(L, Sigma, "lower")) {
    arma::mat Sigma_reg = Sigma + 1e-10 * arma::eye(K, K);
    L = arma::chol(Sigma_reg, "lower");
  }
  arma::vec z(K);
  for (arma::uword k = 0; k < K; ++k) z(k) = N01(gen);
  arma::vec v = mu + L * z;
  const double u = U01(gen);
  const double etax0   = arma::as_scalar(eta.t() * x);
  const double logL_old = static_cast<double>(mi) * etax0 -
                          cumhaz * expgammaZ * std::exp(etax0);
  const double logy = logL_old + std::log(u);
  double theta = U01(gen) * 2.0 * M_PI;
  double theta_min = theta - 2.0 * M_PI;
  double theta_max = theta;
  const double eta_xc = arma::dot(eta, x) - arma::dot(eta, mu);  // eta'(x-mu)
  const double eta_vc = arma::dot(eta, v) - arma::dot(eta, mu);  // eta'(v-mu)
  const double eta_mu = arma::dot(eta, mu);
  double ct = std::cos(theta), st = std::sin(theta);
  for (int it = 0; it < 10000; ++it) {
    ct = std::cos(theta); st = std::sin(theta);
    const double etanx = eta_xc * ct + eta_vc * st + eta_mu;
    const double logL_new = static_cast<double>(mi) * etanx -
                            cumhaz * expgammaZ * std::exp(etanx);
    if (logL_new > logy) break;
    if (theta < 0.0) theta_min = theta; else theta_max = theta;
    theta = theta_min + U01(gen) * (theta_max - theta_min);
  }
  return (x - mu) * ct + (v - mu) * st + mu;
}

// Per-subject Gibbs that accumulates posterior moments in running sums.
// Also stores post-burnin b draws in b_draws_out (K x Nm), used by the NR
// loop to refresh eta-dependent moments without re-running Gibbs.
static void gibbs_one_to_moments(
    const arma::mat& Y,            // K x mi
    const arma::mat& X,            // p_X x mi
    const arma::vec& Z,            // p_Z
    const arma::mat& beta,         // K x p_X
    const arma::mat& inSige,       // K x K
    const arma::mat& inGam,        // K x K
    const arma::vec& inGam_Del,    // K
    const arma::vec& eta,          // K
    const arma::vec& gamma,        // p_Z
    const arma::vec& Del,          // K
    double nu, double cfval,
    unsigned int mi, double cumHaz,
    double DelGamqrp1, double vshape,
    unsigned long nbatch, double burnin_frac,
    const arma::vec& initval,
    std::mt19937& gen,
    // outputs (indexed externally by subject i)
    arma::vec& Eb_out, arma::mat& Ebb_out,
    double& Eexpb_eta_out, arma::vec& Eb_expb_eta_out,
    arma::mat& Ebb_expb_eta_out,
    arma::vec& EVUB_out, arma::vec& EVB_out,
    double& EVU2_out, arma::mat& EVbb_out,
    double& ElogV_out, double& EVU_out,
    double& EV_out, double& EU_out,
    arma::mat& b_draws_out,         // K x Nm, post-burnin b samples
    bool rao_blackwell = false      // closed-form V|b,U and U|V,b moments
) {
  const arma::uword K = beta.n_rows;
  const arma::mat mi_inSige = static_cast<double>(mi) * inSige;
  const double expgammaZ = std::exp(arma::as_scalar(gamma.t() * Z));
  const arma::vec mu_base = inSige * arma::sum(Y - beta * X, 1);

  arma::vec cb = initval.subvec(0, K - 1);
  double cV = initval(K);
  double cU = initval(K + 1);

  const unsigned long burnin = static_cast<unsigned long>(
      std::round(burnin_frac * static_cast<double>(nbatch)));
  const unsigned long Nm = (nbatch > burnin) ? (nbatch - burnin) : nbatch;

  // b_draws_out is shaped K x Nm; the caller is responsible for sizing it
  // appropriately (we just fill columns post-burnin).
  unsigned long b_col = 0;

  // Post-burnin V and U draws, stored alongside b_draws_out so ALL posterior
  // moments can be formed with a few BLAS products after the sampling loop
  // (instead of ~15 small outer products per draw inside it).
  arma::vec V_draws(Nm, arma::fill::zeros);
  arma::vec U_draws(Nm, arma::fill::zeros);

  // Rao-Blackwell storage: per stored draw, the closed-form conditional
  // moments E[V | b_t, U_t] (gamma full-conditional mean), and
  // E[U | V_t, b_t], E[U^2 | V_t, b_t] (truncated-normal moments).
  // Using these instead of the raw V/U draws leaves every expectation
  // unbiased (law of total expectation under stationarity) while removing
  // the conditional variance of V and U from the MC error.
  arma::vec rbV, rbEU, rbEU2;
  if (rao_blackwell) {
    rbV.zeros(Nm); rbEU.zeros(Nm); rbEU2.zeros(Nm);
  }

  if (K == 2) {
    // -------- specialised K==2 kernel: closed-form 2x2 algebra, no
    // LAPACK/heap traffic inside the loop. RNG draw order matches the
    // generic path exactly (gamma, truncnorm, K normals, slice uniforms).
    const double ig00 = inGam(0,0), ig01 = inGam(0,1), ig11 = inGam(1,1);
    const double ms00 = mi_inSige(0,0), ms01 = mi_inSige(0,1), ms11 = mi_inSige(1,1);
    const double d0 = Del(0), d1 = Del(1);
    const double igd0 = inGam_Del(0), igd1 = inGam_Del(1);
    const double e0 = eta(0), e1 = eta(1);
    const double mb0 = mu_base(0), mb1 = mu_base(1);
    double cb0 = cb(0), cb1 = cb(1);

    for (unsigned long it = 0; it < nbatch; ++it) {
      // Update V
      const double bd0 = cb0 - cU * d0, bd1 = cb1 - cU * d1;
      const double quad = bd0 * (ig00 * bd0 + ig01 * bd1)
                        + bd1 * (ig01 * bd0 + ig11 * bd1);
      const double vscale = 2.0 / (quad + nu + (cU - cfval) * (cU - cfval));
      std::gamma_distribution<double> gam_dist(vshape, vscale);
      cV = gam_dist(gen);
      if (cV <= 0.0 || std::isnan(cV)) continue;

      // Update U
      const double trn_mean = (igd0 * cb0 + igd1 * cb1 + cfval) / DelGamqrp1;
      const double trn_sd   = std::sqrt(1.0 / (DelGamqrp1 * cV));
      cU = rtn_std(trn_mean, trn_sd, cfval, gen);
      if (cU < cfval || std::isnan(cU) || std::isinf(cU)) continue;

      // Update b: posterior precision P = mi*inSige + cV*inGam (2x2 sympd)
      const double p00 = ms00 + cV * ig00, p01 = ms01 + cV * ig01,
                   p11 = ms11 + cV * ig11;
      const double det = p00 * p11 - p01 * p01;
      if (!(det > 0.0) || !(p00 > 0.0)) continue;
      // Sigma = P^{-1}, mean = Sigma * rhs
      const double s00 = p11 / det, s01 = -p01 / det, s11 = p00 / det;
      const double r0 = mb0 + cV * cU * igd0, r1 = mb1 + cV * cU * igd1;
      const double m0 = s00 * r0 + s01 * r1, m1 = s01 * r0 + s11 * r1;
      // chol(Sigma) lower
      const double l00 = std::sqrt(s00);
      const double l10 = s01 / l00;
      const double l11sq = s11 - l10 * l10;
      if (!(l11sq > 0.0)) continue;
      const double l11 = std::sqrt(l11sq);

      // GESS slice step (same RNG order as gess_std: K normals, u, theta, ...)
      std::uniform_real_distribution<double> U01(0.0, 1.0);
      std::normal_distribution<double> N01(0.0, 1.0);
      const double z0 = N01(gen), z1 = N01(gen);
      const double v0 = m0 + l00 * z0;
      const double v1 = m1 + l10 * z0 + l11 * z1;
      const double u = U01(gen);
      const double etax0 = e0 * cb0 + e1 * cb1;
      const double logL_old = static_cast<double>(mi) * etax0 -
                              cumHaz * expgammaZ * std::exp(etax0);
      const double logy = logL_old + std::log(u);
      double theta = U01(gen) * 2.0 * M_PI;
      double theta_min = theta - 2.0 * M_PI;
      double theta_max = theta;
      const double eta_xc = e0 * (cb0 - m0) + e1 * (cb1 - m1);
      const double eta_vc = e0 * (v0 - m0) + e1 * (v1 - m1);
      const double eta_mu = e0 * m0 + e1 * m1;
      double ct = std::cos(theta), st = std::sin(theta);
      for (int sl = 0; sl < 10000; ++sl) {
        ct = std::cos(theta); st = std::sin(theta);
        const double etanx = eta_xc * ct + eta_vc * st + eta_mu;
        const double logL_new = static_cast<double>(mi) * etanx -
                                cumHaz * expgammaZ * std::exp(etanx);
        if (logL_new > logy) break;
        if (theta < 0.0) theta_min = theta; else theta_max = theta;
        theta = theta_min + U01(gen) * (theta_max - theta_min);
      }
      const double nb0 = (cb0 - m0) * ct + (v0 - m0) * st + m0;
      const double nb1 = (cb1 - m1) * ct + (v1 - m1) * st + m1;
      if (std::isnan(nb0) || std::isnan(nb1)) continue;
      cb0 = nb0; cb1 = nb1;

      if (it < burnin) continue;
      if (b_col < b_draws_out.n_cols) {
        b_draws_out(0, b_col) = cb0;
        b_draws_out(1, b_col) = cb1;
        V_draws(b_col) = cV;
        U_draws(b_col) = cU;
        if (rao_blackwell) {
          // E[V | b_t, U_t]: gamma full-conditional mean at the CURRENT state
          const double bd0n = cb0 - cU * d0, bd1n = cb1 - cU * d1;
          const double quad_n = bd0n * (ig00 * bd0n + ig01 * bd1n)
                              + bd1n * (ig01 * bd0n + ig11 * bd1n);
          const double vsc_n = 2.0 / (quad_n + nu + (cU - cfval) * (cU - cfval));
          rbV(b_col) = vshape * vsc_n;
          // E[U | V_t, b_t], E[U^2 | V_t, b_t]: truncated normal, lower cfval
          const double tm = (igd0 * cb0 + igd1 * cb1 + cfval) / DelGamqrp1;
          const double ts = std::sqrt(1.0 / (DelGamqrp1 * cV));
          const double alpha = (cfval - tm) / ts;
          const double Qa = R::pnorm(alpha, 0.0, 1.0, 0, 0);   // upper tail
          const double mills = (Qa > 0.0)
              ? R::dnorm(alpha, 0.0, 1.0, 0) / Qa
              : alpha + 1.0 / alpha;                            // asymptote
          const double eu = tm + ts * mills;
          const double var_u = ts * ts * (1.0 + alpha * mills - mills * mills);
          rbEU(b_col)  = eu;
          rbEU2(b_col) = (var_u > 0.0 ? var_u : 0.0) + eu * eu;
        }
        ++b_col;
      }
    }
    cb(0) = cb0; cb(1) = cb1;

  } else {
    // -------- generic-K path (unchanged linear algebra; draws stored for
    // the post-loop BLAS moment pass).
    for (unsigned long it = 0; it < nbatch; ++it) {
      // Update V
      const arma::vec bdiff = cb - cU * Del;
      const double vscale = 2.0 / (arma::as_scalar(bdiff.t() * inGam * bdiff)
                                   + nu + (cU - cfval) * (cU - cfval));
      std::gamma_distribution<double> gam_dist(vshape, vscale);
      cV = gam_dist(gen);
      if (cV <= 0.0 || std::isnan(cV)) continue;

      // Update U
      const double trn_mean = (arma::as_scalar(inGam_Del.t() * cb) + cfval) / DelGamqrp1;
      const double trn_sd   = std::sqrt(1.0 / (DelGamqrp1 * cV));
      cU = rtn_std(trn_mean, trn_sd, cfval, gen);
      if (cU < cfval || std::isnan(cU) || std::isinf(cU)) continue;

      // Update b via GESS
      arma::mat bmG_cov = mi_inSige + cV * inGam;
      if (!arma::inv_sympd(bmG_cov, bmG_cov)) continue;
      arma::vec bmG_mean = bmG_cov * (mu_base + cV * cU * inGam_Del);
      if (bmG_cov.has_nan()) continue;
      cb = gess_std(bmG_mean, bmG_cov, eta, mi, expgammaZ, cumHaz, cb, gen);
      if (cb.has_nan()) continue;

      if (it < burnin) continue;
      if (b_col < b_draws_out.n_cols) {
        b_draws_out.col(b_col) = cb;
        V_draws(b_col) = cV;
        U_draws(b_col) = cU;
        if (rao_blackwell) {
          const arma::vec bdn = cb - cU * Del;
          const double quad_n = arma::as_scalar(bdn.t() * inGam * bdn);
          const double vsc_n = 2.0 / (quad_n + nu + (cU - cfval) * (cU - cfval));
          rbV(b_col) = vshape * vsc_n;
          const double tm = (arma::dot(inGam_Del, cb) + cfval) / DelGamqrp1;
          const double ts = std::sqrt(1.0 / (DelGamqrp1 * cV));
          const double alpha = (cfval - tm) / ts;
          const double Qa = R::pnorm(alpha, 0.0, 1.0, 0, 0);
          const double mills = (Qa > 0.0)
              ? R::dnorm(alpha, 0.0, 1.0, 0) / Qa
              : alpha + 1.0 / alpha;
          const double eu = tm + ts * mills;
          const double var_u = ts * ts * (1.0 + alpha * mills - mills * mills);
          rbEU(b_col)  = eu;
          rbEU2(b_col) = (var_u > 0.0 ? var_u : 0.0) + eu * eu;
        }
        ++b_col;
      }
    }
  }

  // ---- Posterior moments from stored draws, all in BLAS ----------------
  // Successful post-burnin draws occupy columns [0, b_col); any skipped
  // draws (numerical guards) are simply absent from the sums while the
  // denominator stays Nm -- identical to the old running-sum semantics.
  const double inv_Nm = 1.0 / static_cast<double>(Nm);
  const arma::mat B  = b_draws_out.head_cols(b_col);   // K x b_col
  const arma::vec Vv = V_draws.head(b_col);
  const arma::vec Uv = U_draws.head(b_col);

  Eb_out  = arma::sum(B, 1) * inv_Nm;
  Ebb_out = (B * B.t()) * inv_Nm;

  const arma::rowvec w = arma::exp(eta.t() * B);        // exp(eta'b) per draw
  Eexpb_eta_out   = arma::accu(w) * inv_Nm;
  Eb_expb_eta_out = (B * w.t()) * inv_Nm;
  const arma::mat Bw = B.each_row() % arma::sqrt(w);
  Ebb_expb_eta_out = (Bw * Bw.t()) * inv_Nm;

  if (rao_blackwell) {
    // Conditional-expectation (Rao-Blackwell) versions of every V/U moment.
    // Pure-V terms use E[V|b_t,U_t]; mixed V-U terms keep the V draw and use
    // E[U|V_t,b_t] / E[U^2|V_t,b_t]. Both are exact conditional expectations
    // of the same stationary chain, so all moments stay unbiased.
    const arma::vec rV   = rbV.head(b_col);
    const arma::vec rEU  = rbEU.head(b_col);
    const arma::vec rEU2 = rbEU2.head(b_col);
    const arma::vec VEU  = Vv % rEU;       // V_t * E[U|V_t,b_t]
    EVUB_out = (B * VEU) * inv_Nm;
    EVB_out  = (B * rV) * inv_Nm;
    EVU2_out = arma::dot(Vv, rEU2) * inv_Nm;
    const arma::mat Bv = B.each_row() % arma::sqrt(rV.t());
    EVbb_out = (Bv * Bv.t()) * inv_Nm;
    // E[log V|b,U] = digamma(shape) + log(scale), scale = rbV/shape
    ElogV_out = (static_cast<double>(b_col) *
                     (R::digamma(vshape) - std::log(vshape)) +
                 arma::accu(arma::log(rV))) * inv_Nm;
    EVU_out = arma::accu(VEU) * inv_Nm;
    EV_out  = arma::accu(rV) * inv_Nm;
    EU_out  = arma::accu(rEU) * inv_Nm;
  } else {
    const arma::vec VU = Vv % Uv;
    EVUB_out = (B * VU) * inv_Nm;
    EVB_out  = (B * Vv) * inv_Nm;
    EVU2_out = arma::dot(VU, Uv) * inv_Nm;
    const arma::mat Bv = B.each_row() % arma::sqrt(Vv.t());
    EVbb_out = (Bv * Bv.t()) * inv_Nm;
    ElogV_out = arma::accu(arma::log(Vv)) * inv_Nm;
    EVU_out = arma::accu(VU) * inv_Nm;
    EV_out  = arma::accu(Vv) * inv_Nm;
    EU_out  = arma::accu(Uv) * inv_Nm;
  }
}

//' OpenMP-parallel E-step: Gibbs sampling across all subjects, returning
//' posterior moments only (no raw draws). Eliminates per-subject foreach
//' overhead and ~3 GB serialization at n=5000, nbatch=20000.
// [[Rcpp::export]]
List Gibbs_moments_all(
    List Y_split,             // length n; each (mi x K) matrix
    List X_split,             // length n; each (mi x p_X) matrix
    const arma::mat& Z,       // n x p_Z
    const arma::mat& beta,    // K x p_X
    const arma::mat& Sige,    // K x K
    const arma::vec& eta,     // K
    const arma::vec& gamma,   // p_Z
    const arma::vec& Del,     // K
    const arma::mat& Gam,     // K x K
    const double nu,
    const IntegerVector& mi_vec,
    const NumericVector& cumHaz_vec,
    const double cfval,
    const int K,
    const unsigned long nbatch,
    const arma::vec& initval,
    const double burnin_frac = 0.2,
    const int n_threads = 0,
    const unsigned int master_seed = 1,
    const bool rao_blackwell = false
) {
  const int n = Y_split.size();

  // Pre-compute parameter-dependent quantities (shared across subjects)
  const arma::mat inSige = arma::inv_sympd(Sige);
  const arma::mat inGam  = arma::inv_sympd(Gam);
  const arma::vec inGam_Del = inGam * Del;
  const double DelGamqrp1 = arma::as_scalar(Del.t() * inGam_Del) + 1.0;
  const double vshape = nu / 2.0 + 1.0 + (static_cast<double>(K) - 1.0) / 2.0;

  // Convert R lists to std::vectors of arma matrices OUTSIDE the parallel region
  std::vector<arma::mat> Y_list(n), X_list(n);
  for (int i = 0; i < n; ++i) {
    arma::mat Yi = as<arma::mat>(Y_split[i]);
    arma::mat Xi = as<arma::mat>(X_split[i]);
    Y_list[i] = Yi;
    X_list[i] = Xi;
  }

  // Pre-allocate output containers
  arma::mat Eb_mat(n, K, arma::fill::zeros);
  arma::cube Ebb_cube(K, K, n, arma::fill::zeros);
  arma::vec Eexpb_eta_vec(n, arma::fill::zeros);
  arma::mat Eb_expb_eta_mat(n, K, arma::fill::zeros);
  arma::cube Ebb_expb_eta_cube(K, K, n, arma::fill::zeros);
  arma::mat EVUB_mat(n, K, arma::fill::zeros);
  arma::mat EVB_mat(n, K, arma::fill::zeros);
  arma::vec EVU2_vec(n, arma::fill::zeros);
  arma::cube EVbb_cube(K, K, n, arma::fill::zeros);
  arma::vec ElogV_vec(n, arma::fill::zeros);
  arma::vec EVU_vec(n, arma::fill::zeros);
  arma::vec EV_vec(n, arma::fill::zeros);
  arma::vec EU_vec(n, arma::fill::zeros);

  const unsigned long burnin_n = static_cast<unsigned long>(
      std::round(burnin_frac * static_cast<double>(nbatch)));
  const unsigned long Nm = (nbatch > burnin_n) ? (nbatch - burnin_n) : nbatch;
  // b_draws_cube(k, m, i) = k-th coordinate of m-th post-burnin draw, subject i
  arma::cube b_draws_cube(K, Nm, n, arma::fill::zeros);

#ifdef _OPENMP
  if (n_threads > 0) omp_set_num_threads(n_threads);
#endif

#pragma omp parallel
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    // Each thread has its own RNG, seeded from master_seed + tid
    std::mt19937 gen(master_seed + 982451653u * static_cast<unsigned int>(tid + 1));

    arma::vec Eb_i(K), Eb_expb_eta_i(K), EVUB_i(K), EVB_i(K);
    arma::mat Ebb_i(K, K), Ebb_expb_eta_i(K, K), EVbb_i(K, K);
    arma::mat b_draws_i(K, Nm);
    double Eexpb_eta_i, EVU2_i, ElogV_i, EVU_i, EV_i, EU_i;

#pragma omp for schedule(dynamic, 16)
    for (int i = 0; i < n; ++i) {
      arma::vec Z_i = Z.row(i).t();
      // Note: pass Y transposed (K x mi) and X transposed (p_X x mi) to match
      // the original Gibbs() convention.
      arma::mat Yi_t = Y_list[i].t();
      arma::mat Xi_t = X_list[i].t();
      gibbs_one_to_moments(
        Yi_t, Xi_t, Z_i, beta, inSige, inGam, inGam_Del,
        eta, gamma, Del, nu, cfval,
        static_cast<unsigned int>(mi_vec[i]), cumHaz_vec[i],
        DelGamqrp1, vshape,
        nbatch, burnin_frac, initval, gen,
        Eb_i, Ebb_i, Eexpb_eta_i, Eb_expb_eta_i, Ebb_expb_eta_i,
        EVUB_i, EVB_i, EVU2_i, EVbb_i,
        ElogV_i, EVU_i, EV_i, EU_i,
        b_draws_i, rao_blackwell
      );
      b_draws_cube.slice(i) = b_draws_i;
      Eb_mat.row(i)            = Eb_i.t();
      Ebb_cube.slice(i)        = Ebb_i;
      Eexpb_eta_vec(i)         = Eexpb_eta_i;
      Eb_expb_eta_mat.row(i)   = Eb_expb_eta_i.t();
      Ebb_expb_eta_cube.slice(i) = Ebb_expb_eta_i;
      EVUB_mat.row(i)          = EVUB_i.t();
      EVB_mat.row(i)           = EVB_i.t();
      EVU2_vec(i)              = EVU2_i;
      EVbb_cube.slice(i)       = EVbb_i;
      ElogV_vec(i)             = ElogV_i;
      EVU_vec(i)               = EVU_i;
      EV_vec(i)                = EV_i;
      EU_vec(i)                = EU_i;
    }
  }

  return List::create(
    Named("Eb")            = Eb_mat,
    Named("Ebb")           = Ebb_cube,
    Named("Eexpb_eta")     = Eexpb_eta_vec,
    Named("Eb_expb_eta")   = Eb_expb_eta_mat,
    Named("Ebb_expb_eta")  = Ebb_expb_eta_cube,
    Named("EVUB")          = EVUB_mat,
    Named("EVB")           = EVB_mat,
    Named("EVU2")          = EVU2_vec,
    Named("EVbb")          = EVbb_cube,
    Named("ElogV")         = ElogV_vec,
    Named("EVU")           = EVU_vec,
    Named("EV")            = EV_vec,
    Named("EU")            = EU_vec,
    Named("b_draws")       = b_draws_cube,
    Named("Nm")            = static_cast<int>(Nm)
  );
}

//' Fast recomputation of eta-dependent moments (Eexpb_eta, Eb_expb_eta,
//' Ebb_expb_eta) from cached b draws and a new eta. Used inside the
//' (γ, η) Newton-Raphson loop of the M-step to refresh moments without
//' re-running the Gibbs E-step.
// [[Rcpp::export]]
List refresh_eta_moments(
    const arma::cube& b_draws,    // K x Nm x n
    const arma::vec& eta          // K
) {
  const arma::uword K = b_draws.n_rows;
  const arma::uword Nm = b_draws.n_cols;
  const arma::uword n = b_draws.n_slices;
  const double inv_Nm = 1.0 / static_cast<double>(Nm);

  arma::vec Eexpb_eta(n, arma::fill::zeros);
  arma::mat Eb_expb_eta(n, K, arma::fill::zeros);
  arma::cube Ebb_expb_eta(K, K, n, arma::fill::zeros);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (arma::uword i = 0; i < n; ++i) {
    const arma::mat& Bi = b_draws.slice(i);  // K x Nm
    // exp(eta' * b) for each draw m
    const arma::rowvec ebeta = arma::exp(eta.t() * Bi);  // 1 x Nm
    // All three weighted moments as BLAS products (the bb' moment uses
    // sqrt-weighted columns: (B w^{1/2})(B w^{1/2})' = sum_m w_m b_m b_m').
    Eexpb_eta(i) = arma::accu(ebeta) * inv_Nm;
    Eb_expb_eta.row(i) = (Bi * ebeta.t()).t() * inv_Nm;
    const arma::mat Bw = Bi.each_row() % arma::sqrt(ebeta);
    Ebb_expb_eta.slice(i) = (Bw * Bw.t()) * inv_Nm;
  }

  return List::create(
    Named("Eexpb_eta")    = Eexpb_eta,
    Named("Eb_expb_eta")  = Eb_expb_eta,
    Named("Ebb_expb_eta") = Ebb_expb_eta
  );
}
