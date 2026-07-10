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
// marginal squared log likelihood for bivariate discrete time partition
// -------------------------------------------------------------------------
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List BivariateDiscreteTimeLogLik_MarginalSquared(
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
    int K_Time,
    bool SharedFrailty,
    bool RandomEffect,

    unsigned int GH_m,
    arma::vec GH_nodes,
    arma::vec GH_weights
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

  // scale GH nodes according to shared frailty variance
  arma::vec frailty_GH_nodes = sigma_frailty * GH_nodes;
  // scale GH nodes according to random effect variance
  arma::vec RE_GH_nodes = sigma_RE * GH_nodes;

  double logLik = 0.0;
  arma::vec ind_logLik(nSubj, arma::fill::zeros);
  for (std::size_t s = 0; s < nSubj; ++s) {

    // row indices for subject s (terminal & longitudinal)
    uvec idx  = find(ID    == uniq_IDs[s]);
    uvec idxL = find(ID_LM == uniq_IDs[s]);

    // ---- Terminal-event submodel ---------------------------------
    arma::vec linPred_i = linPred.elem(idx);          // base LP
    arma::vec N_i       = conv_to<vec>::from(N.elem(idx));
    arma::mat X_phi_i = X_phi.rows(idx);

    double subj_like = 0.0;

    // ------------------------------------------------------------------
    // 1. Shared Frailty, no Random Effect ------------------------------
    // ------------------------------------------------------------------
    if (SharedFrailty & !RandomEffect) {
      for (unsigned int m = 0; m < GH_m; ++m) {
        double gamma = frailty_GH_nodes[m];
        double w     = GH_weights[m];

        // Terminal event submodel
        arma::vec logTerm_m = N_i % (linPred_i + gamma * alpha - gamma * theta[0] - gamma * (X_phi_i * phi))
          - log1p(exp(linPred_i + gamma * alpha - gamma * theta[0] - gamma * (X_phi_i * phi)));

        // Terminal event submodel: sum if finite
        double logLikTerminal_sum_i = std::accumulate(
          logTerm_m.begin(), logTerm_m.end(), 0.0,
          [](double acc, double val) {
            return std::isfinite(val) ? acc + val : acc;
          }
        );

        double logLikLong_i = 0.0;
        // Longitudinal submodel
        if (idxL.n_elem) {
          arma::vec Y_i   = Y.elem(idxL);

          // patient-specific variance-covariance matrix and mean
          arma::mat Sigma_i = V_K.submat(0, 0, idxL.n_elem-1, idxL.n_elem-1);
          arma::vec mu_i = meanY_pre.elem(idxL) + gamma - gamma * eta[0];
          logLikLong_i = log_dmvnorm(Y_i, mu_i, Sigma_i);
        }

        // sum if finite
        if (!std::isfinite(logLikLong_i)) {
          logLikLong_i = 0;
        }

        if (logLikTerminal_sum_i == 0 & logLikLong_i == 0) {
          continue;
        } else {
          subj_like += std::exp(2 * (logLikTerminal_sum_i + logLikLong_i)) * w;
        }
      }

      double subj_like_log = std::log(subj_like);
      ind_logLik[s] = subj_like_log;

      if (std::isfinite(subj_like_log)) {
        logLik += subj_like_log;
      }
    }

    // ------------------------------------------------------------------
    // 2. Random Effect, no Shared Frailty ------------------------------
    // ------------------------------------------------------------------
    if (!SharedFrailty & RandomEffect) {
      for (unsigned int m = 0; m < GH_m; ++m) {
        double b = RE_GH_nodes[m];
        double w     = GH_weights[m];

        // Terminal event submodel
        arma::vec logTerm_m = N_i % (linPred_i - b * theta[0] - b * (X_phi_i * phi))
          - log1p(exp(linPred_i - b * theta[0] - b * (X_phi_i * phi)));

        // Terminal event submodel: sum if finite
        double logLikTerminal_sum_i = std::accumulate(
          logTerm_m.begin(), logTerm_m.end(), 0.0,
          [](double acc, double val) {
            return std::isfinite(val) ? acc + val : acc;
          }
        );

        double logLikLong_i = 0.0;
        // Longitudinal submodel
        if (idxL.n_elem) {
          arma::vec Y_i   = Y.elem(idxL);

          // patient-specific variance-covariance matrix and mean
          arma::mat Sigma_i = V_K.submat(0, 0, idxL.n_elem-1, idxL.n_elem-1);
          arma::vec mu_i = meanY_pre.elem(idxL) + b - b * eta[0];
          logLikLong_i = log_dmvnorm(Y_i, mu_i, Sigma_i);
        }

        // sum if finite
        if (!std::isfinite(logLikLong_i)) {
          logLikLong_i = 0;
        }

        if (logLikTerminal_sum_i == 0 & logLikLong_i == 0) {
          continue;
        } else {
          subj_like += std::exp(2 * (logLikTerminal_sum_i + logLikLong_i)) * w;
        }
      }

      double subj_like_log = std::log(subj_like);
      ind_logLik[s] = subj_like_log;
      if (std::isfinite(subj_like_log)) {
        logLik += subj_like_log;
      }
    }

    // ------------------------------------------------------------------
    // 3. Shared Frailty, and Random Effect -----------------------------
    // ------------------------------------------------------------------
    if (SharedFrailty & RandomEffect) {

      for (unsigned int m = 0; m < GH_m; ++m) {
        for (unsigned int n = 0; n < GH_m; ++n) {
          double gamma = frailty_GH_nodes[m];
          double w_frailty     = GH_weights[m];

          double b = RE_GH_nodes[n];
          double w_RE = GH_weights[n];

          double w = w_frailty * w_RE;

          // Terminal event submodel
          arma::vec linPred_latent_i = linPred_i + alpha * gamma - (b + gamma) * theta[0] - (b + gamma) * (X_phi_i * phi);
          arma::vec logTerm_m = N_i % (linPred_latent_i)
            - log1p(exp(linPred_latent_i));

          // Terminal event submodel: sum if finite
          double logLikTerminal_sum_i = std::accumulate(
            logTerm_m.begin(), logTerm_m.end(), 0.0,
            [](double acc, double val) {
              return std::isfinite(val) ? acc + val : acc;
            }
          );

          double logLikLong_i = 0.0;
          // Longitudinal submodel
          if (idxL.n_elem) {
            arma::vec Y_i   = Y.elem(idxL);

            // patient-specific variance-covariance matrix and mean
            arma::mat Sigma_i = V_K.submat(0, 0, idxL.n_elem-1, idxL.n_elem-1);
            arma::vec mu_i = meanY_pre.elem(idxL) + gamma - (b + gamma) * eta[0];
            logLikLong_i = log_dmvnorm(Y_i, mu_i, Sigma_i);
          }

          // sum if finite
          if (!std::isfinite(logLikLong_i)) {
            logLikLong_i = 0;
          }

          if (logLikTerminal_sum_i == 0 & logLikLong_i == 0) {
            continue;
          } else {
            subj_like += std::exp(2 * (logLikTerminal_sum_i + logLikLong_i)) * w;
          }
        }
      }
      double subj_like_log = std::log(subj_like);
      ind_logLik[s] = subj_like_log;
      if (std::isfinite(subj_like_log)) {
        logLik += subj_like_log;
      }
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("ind_logLik") = ind_logLik,
    Rcpp::Named("logLik") = logLik
  );
}
