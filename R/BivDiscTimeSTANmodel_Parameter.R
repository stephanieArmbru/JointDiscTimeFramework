#' Function to generate parameter vector and matrix to export correct parameter from STAN model.
#'
#' @param TM.param List of model components for the terminal event submodel.
#' @param LM.param List of model components for the longitudinal submodel.
#' @param RandomEffect Logical indicated if random effect included.
#' @param SharedFrailty Logical indicating if shared frailty included.
#' @param AlphaEst Logical if scale multiplier alpha is estimated.
#' @param Prediction Logical if conditional prediction for validation data are made.
#' @param CondGamma Vector of shared frailty values for conditional prediction (excl. zero).
#' @param LatentPrediction Logical if conditional prediction based on latent trajectory made.
#'
#' @returns List with entry pars for parameter vector to be supplied to HMC sampling function call (argument pars) and entry pars_pred_mat for prediction matrix to be used to format validation predictions.
#' @export
#'
BivDiscTimeSTANmodel_Parameter <- function(TM.param = list(lambda = TRUE,
                                                           xi = TRUE,
                                                           theta = TRUE,
                                                           phi = TRUE),
                                           LM.param = list(zeta = TRUE,
                                                           beta = TRUE,
                                                           eta = TRUE),
                                           RandomEffect = FALSE,
                                           SharedFrailty = TRUE,
                                           AlphaEst = TRUE,
                                           inclGamma = FALSE, inclRandomEffect = FALSE,
                                           Prediction, CondGamma, LatentPrediction) {
  pars <- c()

  if (TM.param$lambda) {
    pars <- c(pars, "lambda")
  }
  if (TM.param$xi) {
    pars <- c(pars, "xi")
  }
  if (TM.param$theta) {
    pars <- c(pars, "vartheta")
  }
  if (TM.param$phi) {
    pars <- c(pars, "varphi")
  }
  if (LM.param$zeta) {
    pars <- c(pars, "zeta")
  }
  if (LM.param$beta) {
    pars <- c(pars, "beta")
  }
  if (LM.param$eta) {
    pars <- c(pars, "eta")
  }

  pars <- c(pars, "sigma")

  if (RandomEffect) {
    pars <- c(pars, "sigma_RE")
    if (inclRandomEffect) {
      pars <- c(pars, "b_i")
    }
  }
  if (SharedFrailty) {
    pars <- c(pars, "sigma_frailty")
    if (inclGamma) {
      pars <- c(pars, "gamma_i")
    }
  }
  if (AlphaEst) {
    pars <- c(pars, "alpha")
  }

  if (Prediction) {
    pars_pred <- c("Pi_gammazero_pred", "Y_gammazero_pred")
    pars_time <- "Time_gammazero_pred"

    if (LatentPrediction) {
      pars_pred <- c(pars_pred, "Pi_gammazero_mean_pred", "Y_gammazero_mean_pred")
    }

    if (!is.null(CondGamma)) {
      for (g in seq_along(CondGamma)) {
        pars_pred <- c(pars_pred,
                       paste0("Pi_gamma", g, "_pred"),
                       paste0("Y_gamma", g, "_pred"))
        pars_time <- c(pars_time,
                       paste0("Time_gamma", g, "_pred"))
      }
    }
  } else {
    pars_pred <- NULL
    pars_time <- NULL
  }


  list(pars = pars,
       Post_pred = pars_pred,
       Time_pred = pars_time) %>%
    return()
}
