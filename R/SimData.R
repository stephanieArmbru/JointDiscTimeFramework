#' Function to simulate design matrix.
#'
#' @param n.sample Number of subjects to be simulated.
#' @param p.bin Number of binary covariates.
#' @param prob.bin Probability for sampling binary covariate; should have length p.bin.
#' @param p.cont Number of continuous Gaussian covariates.
#' @param mu.cont Mean for sampling Gaussian covariates; should have length p.cont.
#' @param sd.cont Standard deviation for sampling Gaussian covariates; should have length p.cont.
#'
#' @return Design matrix.
#' @export
SimDesign <- function(n.sample,
                      p.bin,
                      prob.bin = 0.5,
                      p.cont,
                      mu.cont,
                      sd.cont = 1) {
  p <- 0
  if (!is.null(p.bin)) {p <- p.bin}
  if (!is.null(p.cont)) {p <- p + p.cont}

  if (!is.null(p.bin) && p.bin != length(prob.bin)) {
    stop("The vector prob.bin has to have p.bin length.")
  }
  if (!is.null(p.cont) && p.cont != length(mu.cont)) {
    stop("The vector mu.cont has to have p.cont length.")
  }
  if (!is.null(p.cont) && p.cont != length(sd.cont)) {
    stop("The vector sd.cont has to have p.cont length.")
  }

  X <- array(NA,
             dim = c(n.sample, p))

  if (!is.null(p.cont)) {
    X[, seq(1, p.cont)] <- mapply(function(mu, sd) {
      rnorm(n.sample, mean = mu, sd = sd)
    }, mu.cont, sd.cont)
  }

  if (!is.null(p.bin)) {
    p <- 1
    if (!is.null(p.cont)) {p <- p.cont + 1}
    X[, seq(p, p + p.bin - 1)] <- sapply(prob.bin, function(p) {
      rbinom(n = n.sample,
             size = 1,
             prob = p)
    })
  }
  return(X)
}


#' Function to simulate outcome data in discrete time with relative time zero.
#'
#' @description
#' No left truncation simulated.
#'
#' @param n.sample Number of subjects to be simulated.
#' @param times Discrete time partition to be simulated across; should include time point zero t=0.
#' @param X.T Simulated time-invariate design matrix for terminal event submodel.
#' @param X.L Simulated time-invariate design matrix for longitudinal submodel.
#' @param lambda Terminal event submodel: vector of baseline event rate; might be (1) a constant, or (2) a K-dimensional vector of partition-specific event incidence.
#' @param xi Terminal event submodel: covariate coefficients.
#' @param theta Terminal event submodel: global dependence of order p1 (currently: order p1 = 1 only).
#' @param phi Terminal event submodel: vector of local dependence of order p2; might be (1) a constant, or (2) a K-dimensional vector of partition-specific dependence (currently: order p2 = 1 only).
#' @param zeta Longitudinal submodel: vector of baseline longitudinal marker trend; might be (1) a constant, or (2) a K-dimensional vector of partition-specific baseline values.
#' @param beta Longitudinal submodel: covariate coefficients.
#' @param eta Longitudinal submodel: autoregressive coefficient (currently: order d = 1 only).
#' @param sd.y Longitudinal submodel: standard deviation for independent error on longitudinal marker trajectory.
#' @param RandomEffect Longitudinal submodel: logical to indicate if random intercept included.
#' @param sd.b Longitudinal submodel: standard deviation for subject-specific random intercept.
#' @param SharedFrailty Logical to indicate if shared frailty included.
#' @param sd.frailty Standard deviation for subject-specific shared frailty.
#' @param alpha Multiplier for shared frailty on terminal event linear predictor to adjust for scale difference.
#'
#' @return List of full data set (df.full), observed data set with truncation after terminal event (df.obs), and design matrix (X).
#' @export

SimDat <- function(n.sample = 100,
                   times = seq(0, 100),
                   X.T, X.L,
                   lambda, xi, theta, phi,
                   zeta, beta, eta,
                   sd.y,
                   RandomEffect, sd.b,

                   # splines.lambda = NULL, knots.lambda = NULL,
                   # splines.phi = NULL, knots.lambda = NULL,
                   # splines.zeta = NULL, knots.zeta = NULL,

                   SharedFrailty, sd.frailty, alpha

                   # censoring
                   # cens.poten.rate is not really the censrate --> later
                   # cens.poten.rate = 0
                   # X_Cens #
)
{
  # browser()

  # format discrete time partition
  times_incl_zero <- times
  times <- times[-1]
  # number of partition intervals
  K <- length(times)

  # number of simulated covariates
  p.T <- ncol(X.T)
  p.L <- ncol(X.L)

  if (!is.null(lambda)) {
    if (length(lambda) == 1) {
      lambda <- rep(lambda, K)
    } else if (length(lambda) != K) {
      stop("Lambda should either be a scalar or a partition-specific vector (excl. t=0).")
    }
  }
  if (!is.null(theta) && length(theta) != 1) {
    stop("The scalar theta should have length 1.")
  }
  if (!is.null(phi)) {
    if (length(phi) < K) {
      stop("The vector phi should be a partition-specific vector (excl. t=0).")
    }
  }
  if(length(xi) > p.T) {
    stop("The vector xi should have equal length to the number of simulated covariates.")
  }
  if (!is.null(zeta)) {
    if (length(zeta) == 1) {
      zeta <- c(zeta, rep(0, K))
    } else if (length(zeta) != (K + 1)) {
      stop("Zeta should either be a scalar or a partition-specific vector (incl. t=0).")
    }
  }
  if (!is.null(beta) && length(beta) > p.L) {
    stop("The vector beta should have equal length to the number of simulated covariates.")
  }
  if (!is.null(eta) && length(eta) != 1) {
    stop("The scalar eta should have length 1.")
  }
  if (length(sd.y) != 1 | sd.y <= 0) {
    stop("The input to sd.y should be a positive scalar.")
  }
  if (!is.logical(RandomEffect)) {
    stop("The input to RandomEffect should have type logical.")
  }

  if (RandomEffect && !is.null(sd.b) && (length(sd.b) != 1 | (sd.b <= 0))) {
    stop("The input to sd.b should be a positive scalar.")
  }

  if (!is.logical(SharedFrailty)) {
    stop("The input to SharedFrailty should have type logical.")
  }
  if (is.null(alpha) && SharedFrailty & is.null(sd.frailty)) {
    stop("The input to sd.frailty and alpha should be non-null if a shared frailty is included.")
  }
  if ( !is.null(sd.frailty) && length(sd.frailty) != 1) {
    stop("The input to sd.frailty should be a positive scalar.")
  }
  if (!is.null(alpha) && length(alpha) != 1) {
    stop("The input to alpha should be a scalar.")
  }


  # censoring rate should be positive
  # if (cens.poten.rate < 0) {stop("cens.poten.rate should be non-negative")}

  # X-based linear predictor component
  if (!is.null(xi)) {
    Xxi <- X.T[, seq(1, length(xi)), drop = F] %*% xi
  } else {
    Xxi <- rep(0, n.sample)
  }

  if (!is.null(beta)) {
    Xbeta <- X.L[, seq(1, length(beta)), drop = F] %*% beta
  } else {
    Xbeta <- rep(0, n.sample)
  }

  if (is.null(eta)) {
    eta <- 0
  }

  # subject-specific SharedFrailty
  if (SharedFrailty) {
    i.frail <- rnorm(n.sample,
                     mean = 0, sd = sd.frailty)
  } else {
    i.frail <- rep(0, n.sample)
  }

  if (is.null(alpha)) {
    alpha <- 0
  }

  # subject-specific random effect
  if (!is.null(sd.b)) {
    i.RE <- rnorm(n.sample, mean = 0, sd = sd.b)
  } else {
    i.RE <- rep(0, n.sample)
  }

  # terminal event risk indicator
  # baseline: all patients are at risk (I = 0)
  N.T <- array(0,
               dim = c(n.sample,
                       length(times_incl_zero)))

  # terminal event probability array over time
  Prob.T <- array(0,
                  dim = c(n.sample,
                          length(times_incl_zero)))

  # time to terminal event
  Time.T <- array(max(times_incl_zero),
                  dim = n.sample)

  # longitudinal marker
  Y.traj <- array(NA,
                  dim = c(n.sample,
                          length(times_incl_zero)))

  # Longitudinal submodel
  # baseline Y_0
  Y.traj[, 1] <- as.matrix(rnorm(n = n.sample,
                                 mean = zeta[1] + Xbeta + i.frail + i.RE,
                                 sd = sd.y))


  # autoregressive simulation
  for (i in seq_len(n.sample)) {
    for (k in seq(2, K + 1)) {
      # (zeta[1] + zeta[k])
      Y.mean.k.i <- Xbeta[i] + eta * (Y.traj[i, k - 1]) + i.frail[i] + i.RE[i] + zeta[k]
      err.k.i <- rnorm(1, mean = 0, sd = sd.y)
      Y.traj[i, k] <- Y.mean.k.i + err.k.i
    }
  }

  # truncated Y which will be observed
  Y.traj.trunc <- Y.traj

  # run through all partitions (+1 indexing due to zero time point, K number of non-zero partitions)
  for(k in seq(2, K + 1)) {
    at.risk.T <- N.T[, k - 1] == 0

    # terminal event submodel
    # global / local dependence component
    marker.k <- 0
    if (!is.null(theta)) {
      marker.k <- marker.k + theta * (Y.traj[, k - 1])
    }
    if (!is.null(phi)) {
      marker.k <- marker.k + phi[k - 1] * (Y.traj[, k - 1])
    }

    # linear predictor
    lin.pred.k <- lambda[k - 1] + marker.k + Xxi + alpha * i.frail

    # probability
    probs.T <- plogis(lin.pred.k, location = 0, scale = 1)

    # if scalar
    if (length(probs.T) == 1) {
      probs.T <- rep(probs.T, n.sample)
    }


    # if people still at risk
    if (!is.na(sum(at.risk.T)) & sum(at.risk.T) > 0) {
      # save patient-specific probability for those at risk only
      Prob.T[at.risk.T, k] <- probs.T[at.risk.T]

      # draw binomial random variable for those still at risk
      N.T[at.risk.T, k] <- rbinom(sum(at.risk.T), 1, Prob.T[at.risk.T, k])

      # which patient experienced the terminal event in the current partition
      happened.T <- N.T[at.risk.T, k] == 1
      # longitudinal submodel: observation truncated by terminal event
      Y.traj.trunc[at.risk.T, k][happened.T] = NA

      if (!is.na(sum(happened.T)) & (sum(happened.T) > 0)) {
        # impute time of terminal event within interval
        Time.T[at.risk.T][happened.T] <- runif(sum(happened.T),
                                               min = times_incl_zero[k - 1],
                                               max = times_incl_zero[k])
      }
    }

    # define counting process
    if (k < K + 1)  {
      N.T[N.T[, k] == 1, k + 1] <- 1
      # longitudinal submodel: observation truncated by terminal event
      Y.traj.trunc[N.T[, k] == 1, k + 1] <- NA
    }
  }

  # transform to data frame for trajectory beyond terminal event
  Y.traj.df <- Y.traj %>%
    as.data.frame() %>%
    mutate(ID = seq(1, n.sample))
  colnames(Y.traj.df) <- c(times_incl_zero, "ID")
  N.T.df <- N.T %>%
    as.data.frame() %>%
    mutate(ID = seq(1, n.sample))
  colnames(N.T.df) <- c(times_incl_zero, "ID")

  # transform to long format
  Y.traj.df.long <- Y.traj.df %>%
    gather(key = "Time",
           value = "Y", -ID)
  N.T.df.long <- N.T.df %>%
    gather(key = "Time",
           value = "N", -ID)

  # transform to data frame with truncated trajectories
  Y.traj.trunc.df <- Y.traj.trunc %>%
    as.data.frame() %>%
    mutate(ID = seq(1, n.sample))
  colnames(Y.traj.trunc.df) <- c(times_incl_zero, "ID")

  # transform to long format
  Y.traj.trunc.df.long <- Y.traj.trunc.df %>%
    gather(key = "Time",
           value = "Y", -ID)

  # design matrix for terminal event submodel
  X.T.df <- X.T %>%
    as.data.frame()
  colnames(X.T.df) <- paste0("X_T", seq(1, p.T))
  X.T.df$ID <- seq(1, n.sample)

  # design matrix for longitudinal submodel
  X.L.df <- X.L %>%
    as.data.frame()
  colnames(X.L.df) <- paste0("X_L", seq(1, p.L))
  X.L.df$ID <- seq(1, n.sample)

  X_df <- inner_join(X.T.df, X.L.df, by = "ID") %>%
    mutate(frailty = i.frail)


  # merge relevant data sets
  df.return.prelim <- inner_join(N.T.df.long,
                                 X_df,
                                 by = "ID")

  df.full.return.prelim <- inner_join(Y.traj.df.long,
                                      df.return.prelim,
                                      by = c("ID", "Time"))
  df.trunc.return.prelim <- inner_join(Y.traj.trunc.df.long,
                                       df.return.prelim,
                                       by = c("ID", "Time"))

  # full data set, ignoring truncation by terminal event
  df.full.return <- df.full.return.prelim %>%
    mutate(Time = as.numeric(Time)) %>%
    group_by(ID) %>%
    mutate(TM = rank(Time)) %>%
    ungroup() %>%
    arrange(Time, ID)

  # observed data set, including truncation by terminal event
  df.obs.return <- df.trunc.return.prelim %>%
    mutate(Time = as.numeric(Time)) %>%
    group_by(ID) %>%
    arrange(Time) %>%
    mutate(obs_post_TE = cumsum(N)) %>%
    filter(obs_post_TE <= 1) %>%
    ungroup() %>%
    arrange(Time, ID) %>%
    dplyr::select(-obs_post_TE)


  return(list(df.full = df.full.return,
              df.obs = df.obs.return,
              X = X_df
              )
  )
}


