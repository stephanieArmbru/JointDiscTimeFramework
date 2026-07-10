#include <RcppArmadillo.h>
#include <cmath>
#include <random>
using namespace Rcpp;
using namespace arma;


// -------------------------------------------------------------------------
// marginal posterior predictive for bivariate discrete time partition
// -------------------------------------------------------------------------
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List BivariateDiscreteTimePrediction_Marginal(
    arma::mat lambda,
    arma::mat xi,
    arma::mat theta,
    arma::mat phi,
    arma::mat zeta,
    arma::mat beta,
    arma::mat eta,
    arma::vec sigma,
    arma::vec sigma_b,
    arma::vec sigma_gamma,
    arma::vec alpha,

    arma::vec Y_base,

    arma::vec ID,
    arma::mat X_lambda,
    arma::mat X_xi,
    arma::mat X_phi,
    arma::mat X_zeta,
    arma::mat X_beta,

    arma::vec Time,
    int K_Time,
    int nSample,
    int nSubj
)
{
  // Create random engine
  std::random_device rd;
  std::mt19937 gen(rd());

  // save across samples
  arma::mat Y_hat_mat(nSubj * K_Time, nSample, arma::fill::zeros);
  arma::mat Mu_hat_mat(nSubj * K_Time, nSample, arma::fill::zeros);
  arma::mat Pi_hat_mat(nSubj * K_Time, nSample, arma::fill::zeros);
  arma::mat Time_hat_mat(nSubj, nSample, arma::fill::zeros);


  arma::vec ID_pred(nSubj * K_Time);
  arma::vec Time_point(nSubj * K_Time);


  for (std::size_t s = 0; s < nSample; ++s) {
    // extract posterior samples from parameters
    arma::vec lambda_sample = lambda.row(s).t();
    arma::vec xi_sample = xi.row(s).t();
    double theta_sample = theta(s, 0);
    arma::vec phi_sample = phi.row(s).t();
    arma::vec zeta_sample = zeta.row(s).t();
    arma::vec beta_sample = beta.row(s).t();
    double eta_sample = eta(s, 0);

    double sigma_sample = sigma[s];
    double sigma_b_sample = sigma_b[s];
    double sigma_gamma_sample = sigma_gamma[s];
    double alpha_sample = alpha[s];

    // sample random effect and shared frailty from posterior distribution

    arma::vec b(nSubj, arma::fill::zeros);
    if (sigma_b_sample != 0) {
      for (std::size_t i = 0; i < nSubj; ++i) {
        std::normal_distribution<double> normal_dist(0, sigma_b_sample);
        b(i) = normal_dist(gen);
      }
    }

    arma::vec gamma(nSubj, arma::fill::zeros);
    if (sigma_gamma_sample != 0) {
      for (std::size_t i = 0; i < nSubj; ++i) {
        std::normal_distribution<double> normal_dist(0, sigma_gamma_sample);
        gamma(i) = normal_dist(gen);
      }
    }

    arma::vec Y_lag = Y_base;
    arma::vec mu_lag = Y_base;

    // at risk
    arma::vec atRisk(nSubj, arma::fill::ones);

    // to save
    arma::vec Time_hat(nSubj);
    Time_hat.fill(arma::datum::nan);
    arma::vec Pi_hat_pred(nSubj * K_Time);
    arma::vec Y_hat_pred(nSubj * K_Time);
    Y_hat_pred.fill(arma::datum::nan);
    arma::vec Mu_hat_pred(nSubj * K_Time);

    for (std::size_t k = 0; k < K_Time; ++k) {
      int start = k * nSubj;

      // linear predictors
      arma::vec linPred_N_prelim = X_lambda.rows(start, start + nSubj - 1) * lambda_sample + X_xi.rows(start, start + nSubj - 1) * xi_sample;
      arma::vec linPred_Y_prelim = X_zeta.rows(start, start + nSubj - 1) * zeta_sample + X_beta.rows(start, start + nSubj - 1) * beta_sample;

      arma::vec linPred_N = linPred_N_prelim + theta_sample * Y_lag + (X_phi.rows(start, start + nSubj - 1) * phi_sample) % Y_lag;
      arma::vec linPred_Y = linPred_Y_prelim + eta_sample * Y_lag;

      arma::vec linPred_pi = linPred_N_prelim + theta_sample * mu_lag + (X_phi.rows(start, start + nSubj - 1) * phi_sample) % mu_lag;
      arma::vec linPred_mu = linPred_Y_prelim + eta_sample * mu_lag;

      arma::vec linPred_N_RE_SF = linPred_N + alpha_sample * gamma - theta_sample * (b + gamma) - (X_phi.rows(start, start + nSubj - 1) * phi_sample) % (b + gamma);
      arma::vec linPred_Y_RE_SF = linPred_Y + (1 - eta_sample) * (gamma + b);

      arma::vec linPred_pi_RE_SF = linPred_pi + alpha_sample * gamma - theta_sample * (b + gamma) - (X_phi.rows(start, start + nSubj - 1) * phi_sample) % (b + gamma);
      arma::vec linPred_mu_RE_SF = linPred_mu + (1 - eta_sample) * (gamma + b);

      arma::vec Y_hat(nSubj);
      arma::vec mu_hat(nSubj);

      for (std::size_t i = 0; i < nSubj; ++i) {
        double mu_i = linPred_Y_RE_SF[i];
        double linPred_N_i = linPred_N_RE_SF[i];
        double pi_i = 1.0 / (1.0 + std::exp(-linPred_N_i));

        std::normal_distribution<double> normal_dist(mu_i, sigma_sample);
        double Y_i_hat = normal_dist(gen);

        std::bernoulli_distribution bern_dist(pi_i);
        bool N_i_hat = bern_dist(gen);

        // save preliminary
        Y_hat(i) = Y_i_hat;
        mu_hat(i) = linPred_mu_RE_SF[i];

        if (N_i_hat == 1 && atRisk[i] == 1) {
          Y_hat_pred(start + i) = Y_i_hat;
          Time_hat(i) = Time[k];

          atRisk(i) = 0;
        } else if (N_i_hat == 0 && atRisk[i] == 1) {
          // save Y only if terminal event did not occur
          Y_hat_pred(start + i) = Y_i_hat;
        }

        // save over time
        Mu_hat_pred(start + i) = linPred_mu_RE_SF[i];
        Pi_hat_pred(start + i) = 1.0 / (1.0 + std::exp(-linPred_pi_RE_SF[i]));
        if (s == 0) {
          ID_pred(start + i) = ID[i];
          Time_point(start + i) = Time[k];
        }
      }

      // assign lagged vector
      Y_lag = Y_hat;
      mu_lag = mu_hat;
    }

    // save generated vectors
    Y_hat_mat.col(s) = Y_hat_pred;
    Mu_hat_mat.col(s) = Mu_hat_pred;
    Pi_hat_mat.col(s) = Pi_hat_pred;
    Time_hat_mat.col(s) = Time_hat;

  }

  return Rcpp::List::create(
    Rcpp::Named("ID") = ID_pred,
    Rcpp::Named("TimePoint") = Time_point,
    Rcpp::Named("Y_hat") = Y_hat_mat,
    Rcpp::Named("Mu_hat") = Mu_hat_mat,
    Rcpp::Named("Pi_hat") = Pi_hat_mat,
    Rcpp::Named("Time_hat") = Time_hat_mat
  );
}

