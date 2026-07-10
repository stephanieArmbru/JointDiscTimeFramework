#' Function to format data to generate joint predictions.
#'
#' @description
#' This function formats a data set to be used in functions BivDiscTimePrediction_Conditional() or BivDiscTimePrediction_Marginal() to generate joint predictions.
#' The data must be in long format, that is it must have a row for each patient and time over which patient should we predicted.
#' If covariates are constant over time, repeat over time for each patient.
#' The lists TM.formula and LM.formula describe which columns in data constitute the design matrices.
#' TM.formula must include entries lambda, xi, phi.basis. LM.formula must include zeta and beta.
#'
#' @param data Data frame for patients to be predicted in long format.
#' @param TM.formula List that describe the design matrices defined by terminal event submodel and required for prediction.
#' @param LM.formula List that describe the design matrices defined by longitudinal submodel and required for prediction.
#'
#' @returns Formatted data list containing list entries as required to sample from posterior predictive distribution.
#' @export
#'
BivDiscTime_FormatPredictionData <- function(data,
                                             TM.formula,
                                             LM.formula) {
  data.list <- list()

  # baseline outcomes
  min_Time <- min(data$Time)
  data.list$Y_val_base <- data %>%
    filter(Time == min_Time) %>%
    pull(Y)

  data <- data %>%
    filter(Time > min_Time)

  ## ID, sample sizes and discrete time duration
  data.list$IDs_val <- unique(data$ID)
  n_val <- data$ID %>% n_distinct()
  data.list$n_val <- n_val

  data.list$Time <- unique(data$Time)
  K <- data$Time %>% n_distinct()
  data.list$K <- K

  ## design matrices
  if (!is.null(TM.formula$lambda)) {
    X.lambda <- model.matrix(as.formula(TM.formula$lambda), data)
    data.list$X_val_lambda <- X.lambda
  } else if (is.null(TM.formula$lambda)) {
    data.list$X_val_lambda <- matrix(rep(0, n_val * K),
                                     nrow = n_val * K, ncol = 1)
  }

  if (!is.null(TM.formula$xi)) {
    X.xi <- model.matrix(as.formula(TM.formula$xi), data)[ , -1, drop = FALSE]
    data.list$X_val_xi <- X.xi
  } else if (is.null(TM.formula$xi)) {
    data.list$X_val_xi <- matrix(rep(0, n_val * K),
                                 nrow = n_val * K, ncol = 1)
  }

  if (!is.null(TM.formula$phi.basis)) {
    X.phi <- model.matrix(as.formula(TM.formula$phi.basis), data)[ , -1, drop = FALSE]
    data.list$X_val_phi <- X.phi
  } else if (is.null(TM.formula$phi.basis)) {
    data.list$X_val_phi <- matrix(rep(0, n_val * K),
                                  nrow = n_val * K, ncol = 1)
  }

  if (!is.null(LM.formula$zeta)) {
    X.zeta <- model.matrix(as.formula(LM.formula$zeta), data)
    data.list$X_val_zeta <- X.zeta
  } else if (is.null(LM.formula$zeta)) {
    data.list$X_val_zeta <- matrix(rep(0, n_val * K),
                                   nrow = n_val * K, ncol = 1)
  }

  if (!is.null(LM.formula$beta)) {
    X.beta <- model.matrix(as.formula(LM.formula$beta), data)[ , -1, drop = FALSE]

    data.list$X_val_beta <- X.beta
  } else if (is.null(LM.formula$beta)) {
    data.list$X_val_beta <- matrix(rep(0, n_val * K),
                                   nrow = n_val * K, ncol = 1)
  }

  return(data.list)
}



#' Function to format joint posterior predictions.
#'
#' @description This function estimates the partly conditional mean and the cumulative incidence function, and formats the patient-specific joint posterior predictions.
#'
#' @param pred.list List of joint predictions, as returned by functions BivDiscTimePrediction_Conditional or BisDiscTimePrediction_Marginal().
#' @param alpha.ECI Significance level for empirical credibility interval. Default set to 0.05.
#' @param thin.prop Proportion to thin posterior predictive samples.
#'
#' @returns List with (1) partly conditional mean (PartCondMean), (2) cumulative incidence function (CIF) and (3) subset of joint posterior predictions (JointPred).
#' @export
#'
BivDiscTimePrediction_Formatting <- function(pred.list,
                                             alpha.ECI = 0.05,
                                             thin.prop) {

  # characterization of joint prediction
  # partly conditional mean
  Mu_hat_mean <- rowMeans(pred.list$Mu_hat)
  Mu_hat_lower <- apply(pred.list$Mu_hat, MARGIN = 1, FUN = function(x){quantile(x, alpha.ECI / 2)})
  Mu_hat_upper <- apply(pred.list$Mu_hat, MARGIN = 1, FUN = function(x){quantile(x, 1 - alpha.ECI / 2)})

  Mu_hat_df <- data.frame(ID = pred.list$ID,
                          Time = pred.list$Time,
                          Mu = Mu_hat_mean,
                          Mu_lower = Mu_hat_lower,
                          Mu_upper = Mu_hat_upper)

  # estimate cumulative incidence function
  Pi_hat_mean <- rowMeans(pred.list$Pi_hat)
  Pi_hat_lower <- apply(pred.list$Pi_hat, MARGIN = 1, FUN = function(x){quantile(x, alpha.ECI / 2)})
  Pi_hat_upper <- apply(pred.list$Pi_hat, MARGIN = 1, FUN = function(x){quantile(x, 1 - alpha.ECI / 2)})

  Pi_hat_df <- data.frame(ID = pred.list$ID,
                          Time = pred.list$Time,
                          Pi = Pi_hat_mean,
                          Pi_upper = Pi_hat_upper,
                          Pi_lower = Pi_hat_lower) %>%
    group_by(ID) %>%
    arrange(Time) %>%
    mutate(Pi_lag = c(0, na.omit(lag(Pi))),
           Pi_lower_lag = c(0, na.omit(lag(Pi_lower))),
           Pi_upper_lag = c(0, na.omit(lag(Pi_upper))),

           Surv = cumprod(1 - Pi_lag),
           Surv_lower = cumprod(1 - Pi_lower_lag),
           Surv_upper = cumprod(1 - Pi_upper_lag),

           Prob = Pi * Surv,
           Prob_lower = Pi_lower * Surv_lower,
           Prob_upper = Pi_upper * Surv_upper,

           CIF = cumsum(Prob),
           CIF_lower = cumsum(Prob_lower),
           CIF_upper = cumsum(Prob_upper)
    ) %>%
    ungroup()

  # joint prediction
  S <- pred.list$Y_hat %>% ncol()

  S_sample <- sample(seq(1, S),
                     size = S * thin.prop,
                     replace = FALSE)

  Y_hat <- pred.list$Y_hat[, S_sample, drop = FALSE]
  Y_hat_df <- cbind(data.frame(ID = pred.list$ID,
                               Time = pred.list$Time),
                    Y_hat) %>%
    pivot_longer(names_to = "Sample",
                 values_to = "Y_hat",
                 -c("ID", "Time"))

  Time_hat <- pred.list$Time_hat[, S_sample, drop = FALSE]
  Time_hat_df <- cbind(data.frame(ID = unique(pred.list$ID)),
                       Time_hat) %>%
    pivot_longer(names_to = "Sample",
                 values_to = "Time_hat",
                 -c("ID"))

  joint_pred <- full_join(Y_hat_df,
                          Time_hat_df,
                          by = c("ID", "Sample"))

  return(
    list(
      PartCondMean = Mu_hat_df,
      CIF = Pi_hat_df,
      JointPred = joint_pred
    )
  )

}
