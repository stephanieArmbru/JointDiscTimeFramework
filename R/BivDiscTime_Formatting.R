#' Function to format observed data for STAN model.
#'
#' @description
#' This function formats observed data in long format such that is can be used when fitting a Bivariate Discrete Time STAN model.
#' If data not in long form, please use function BivDiscTime_FormatObsData() first.
#'
#' @param obs.data Observed data frame in long format.
#' @param TM.formula List with entries for lambda, xi, vartheta, varphi.basis, varphi.Y that describe the model components to be included.
#' @param LM.formula List with entries for zeta, beta, eta that describe the model components to be included.
#'
#' @returns Formatted data list containing list entries as required by the STAN model.
#' @export
#'
BivDiscTime_FormatData <- function(obs.data,
                                   TM.formula,
                                   LM.formula) {

  data.list <- list()

  ## sample sizes and discrete time duration
  n_TE <- obs.data %>% nrow()
  data.list$n_obs_TE <- n_TE
  n_L <- length(na.omit(obs.data$Y))
  data.list$n_obs_L <- n_L
  data.list$n_ids <- length(unique(obs.data$ID))

  data.list$IDs <- unique(obs.data$ID)
  data.list$IDs_TE_over_time <- obs.data$ID

  K <- length(unique(obs.data$Time))
  data.list$K <- K

  # # mean time point
  # data.list$mean_time <- mean(unique(obs.data$Time))

  # construct complete design matrix
  X_TE <- list()
  j_TE <- 1

  ## design matrices
  if (!is.null(TM.formula$lambda)) {
    X.lambda <- model.matrix(as.formula(TM.formula$lambda), obs.data)
    p.lambda <- ncol(X.lambda)

    data.list$X_lambda <- X.lambda
    data.list$p_lambda <- p.lambda

    X_TE[[j_TE]] <- X.lambda
    j_TE <- j_TE + 1
  } else if (is.null(TM.formula$lambda)) {
    data.list$X_lambda <- matrix(rep(0, n_TE),
                                 nrow = n_TE, ncol = 1)
    data.list$p_lambda <- 0
  }

  if (!is.null(TM.formula$xi)) {
    X.xi <- model.matrix(as.formula(TM.formula$xi), obs.data)[ , -1, drop = FALSE]
    p.xi <- ncol(X.xi)

    data.list$X_xi <- X.xi
    data.list$p_xi <- p.xi

    X_TE[[j_TE]] <- X.xi
    j_TE <- j_TE + 1
  } else if (is.null(TM.formula$xi)) {
    data.list$X_xi <- matrix(rep(0, n_TE),
                             nrow = n_TE, ncol = 1)
    data.list$p_xi <- 0
  }

  if (!is.null(TM.formula$theta)) {
    X.theta <- model.matrix(as.formula(TM.formula$theta), obs.data)[ , -1, drop = FALSE]
    p.theta <- ncol(X.theta)

    data.list$X_theta <- X.theta
    data.list$p_theta <- p.theta

    X_TE[[j_TE]] <- X.theta
    j_TE <- j_TE + 1
  } else if (is.null(TM.formula$theta)) {
    data.list$X_theta <- matrix(rep(0, n_TE),
                                nrow = n_TE, ncol = 1)
    data.list$p_theta <- 0
  }

  if (!is.null(TM.formula$phi.basis)) {
    X.phi <- model.matrix(as.formula(TM.formula$phi.basis), obs.data)[ , -1, drop = FALSE]
    Y.phi <- model.matrix(as.formula(TM.formula$phi.Y), obs.data)[ , -1, drop = TRUE]
    p.phi <- ncol(X.phi)

    # elementwise multiplication
    XY.phi <- X.phi * Y.phi

    data.list$X_phi <- X.phi
    data.list$Y_phi <- Y.phi
    data.list$XY_phi <- XY.phi
    data.list$p_phi <- p.phi

    X_TE[[j_TE]] <- XY.phi
  } else if (is.null(TM.formula$phi.basis)) {
    data.list$X_phi <- matrix(rep(0, n_TE),
                              nrow = n_TE, ncol = 1)
    data.list$Y_phi <- matrix(rep(0, n_TE),
                              nrow = n_TE, ncol = 1)
    data.list$XY_phi <- matrix(rep(0, n_TE),
                              nrow = n_TE, ncol = 1)
    data.list$p_phi <- 0
  }

  # add full design matrix
  data.list$X_TE <- rlist::list.cbind(X_TE)


  X_L <- list()
  j_L <- 1

  obs.data.LM <- obs.data %>%
    filter(!is.na(Y))
  data.list$IDs_L_over_time <- obs.data.LM$ID

  if (!is.null(LM.formula$zeta)) {
    X.zeta <- model.matrix(as.formula(LM.formula$zeta), obs.data.LM)
    p.zeta <- ncol(X.zeta)

    data.list$X_zeta <- X.zeta
    data.list$p_zeta <- p.zeta

    X_L[[j_L]] <- X.zeta
    j_L <- j_L + 1
  } else if (is.null(LM.formula$zeta)) {
    data.list$X_zeta <- matrix(rep(0, n_L),
                               nrow = n_L, ncol = 1)
    data.list$p_zeta <- 0
  }

  if (!is.null(LM.formula$beta)) {
    X.beta <- model.matrix(as.formula(LM.formula$beta), obs.data.LM)[ , -1, drop = FALSE]
    p.beta <- ncol(X.beta)

    data.list$X_beta <- X.beta
    data.list$p_beta <- p.beta

    X_L[[j_L]] <- X.beta
    j_L <- j_L + 1
  } else if (is.null(LM.formula$beta)) {
    data.list$X_beta <- matrix(rep(0, n_L),
                               nrow = n_L, ncol = 1)
    data.list$p_beta <- 0
  }

  if (!is.null(LM.formula$eta)) {
    X.eta <- model.matrix(as.formula(LM.formula$eta), obs.data.LM)[ , -1, drop = FALSE]
    p.eta <- ncol(X.eta)

    data.list$X_eta <- X.eta
    data.list$p_eta <- p.eta

    X_L[[j_L]] <- X.eta
  } else if (is.null(LM.formula$eta)) {
    data.list$X_eta <- matrix(rep(0, n_L),
                              nrow = n_L, ncol = 1)
    data.list$p_eta <- 0
  }

  # add full design matrix
  data.list$X_L <- rlist::list.cbind(X_L)

  ## outcomes
  data.list$N <- obs.data$N
  data.list$Y <- obs.data.LM$Y

  return(data.list)
}

