#include <RcppArmadillo.h>
#include <cmath>
using namespace Rcpp;
using namespace arma;

// ------------------------------------------------------------------
//  log-density of a multivariate normal  N(mu, Sigma)
// ------------------------------------------------------------------
inline double log_dmvnorm(arma::vec x,
                          arma::vec mu,
                          arma::mat Sigma)
{
  const double log2pi = std::log(2.0 * M_PI);
  mat L = chol(Sigma);
  vec           z     = solve(trimatu(L.t()), x - mu);
  double quad        = dot(z, z);
  double log_det     = 2.0 * sum(log(L.diag()));
  return -0.5 * (x.n_elem * log2pi + log_det + quad);
}

// -------------------------------------------------------------------------
// conditional log likelihood for bivariate discrete time partition
// -------------------------------------------------------------------------
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List BivariateDiscreteTimeLogLik_Conditional(
    arma::vec lambda,
    arma::vec xi,
    arma::vec theta,
    arma::vec phi,
    arma::vec zeta,
    arma::vec beta,
    arma::vec eta,
    double sigma,
    double sigma_RE,
    double sigma_frailty,
    double alpha,

    arma::vec gamma,
    arma::vec b,

    arma::mat X_lambda,
    arma::mat X_xi,
    arma::mat X_theta,
    arma::mat X_phi,
    arma::mat XY_phi,
    arma::mat X_zeta,
    arma::mat X_beta,
    arma::mat X_eta,

    arma::vec Y,
    arma::vec N,

    arma::uvec ID,
    arma::uvec ID_LM,
    int K_Time
)
{
  double sigma_sq_y = std::pow(sigma, 2);

  arma::vec linPred = X_lambda * lambda
  + X_xi     * xi
  + X_theta  * theta
  + XY_phi * phi;

  arma::vec meanY_pre = X_beta * beta + eta[0] * X_eta + X_zeta * zeta;

  // Assuming ID arma::uvec:
  arma::uvec uniq_IDs = arma::unique(ID);
  std::size_t nSubj = uniq_IDs.n_elem;

  // Covariance matrix V_K and (if needed) I_Lag_K
  arma::mat V_K = sigma_sq_y * eye<mat>(K_Time, K_Time);

  double logLik = 0.0;
  arma::vec ind_logLik(nSubj, arma::fill::zeros);

  for (std::size_t s = 0; s < nSubj; ++s) {
    double logLik_i  = 0.0;
    // row indices for subject s (terminal & longitudinal)
    uvec idx  = find(ID    == uniq_IDs[s]);
    uvec idxL = find(ID_LM == uniq_IDs[s]);

    // shared frailty
    double gamma_i = gamma[s];
    // random effect
    double b_i = b[s];


    // ---- Terminal-event submodel ---------------------------------
    arma::vec linPred_i = linPred.elem(idx);
    arma::vec N_i       = conv_to<vec>::from(N.elem(idx));
    arma::mat X_phi_i = X_phi.rows(idx);

    arma::vec linPred_latent_i = linPred_i + alpha * gamma_i - (b_i + gamma_i) * theta[0] - (b_i + gamma_i) * (X_phi_i * phi);

    // Terminal-event submodel
    arma::vec logTerm  = N_i % linPred_latent_i - log1p(exp(linPred_latent_i));

    // Terminal event submodel: sum if finite
    double logLikTerminal_sum_i = std::accumulate(
      logTerm.begin(), logTerm.end(), 0.0,
      [](double acc, double val) {
        return std::isfinite(val) ? acc + val : acc;
      }
    );
    logLik += logLikTerminal_sum_i;
    logLik_i += logLikTerminal_sum_i;

    // Longitudinal submodel
    double logLikLong_i = 0.0;
    if (idxL.n_elem) {
      arma::vec Y_i   = Y.elem(idxL);

      // patient-specific variance-covariance matrix and mean
      arma::mat Sigma_i = V_K.submat(0, 0, idxL.n_elem-1, idxL.n_elem-1);
      arma::vec mu_i = meanY_pre.elem(idxL) + gamma_i + b_i - gamma_i * eta[0] - b_i * eta[0];
      logLikLong_i = log_dmvnorm(Y_i, mu_i, Sigma_i);
    }
    logLik_i += logLikLong_i;

    // Longitudinal submodel: sum if finite
    if (std::isfinite(logLikLong_i)) {
      logLik += logLikLong_i;
    }

    ind_logLik[s] = logLik_i;
  }

  return Rcpp::List::create(
    Rcpp::Named("ind_logLik") = ind_logLik,
    Rcpp::Named("logLik") = logLik
  );
}

