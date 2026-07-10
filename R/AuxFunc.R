##### AUXILIARY FUNCTIONS #####
# Load + Format -----------------------------------------------------------
#' Helper to load R Data and assign to variable.
#'
#' @param filename Filename from which to load R Data
#'
#' @return R Data
#' @useDynLib JointDiscTimeFramework, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @import MASS mvtnorm rlist statmod
#' @export
loadRData <- function(filename) {
  # Create a new temporary environment
  temp_env <- new.env()

  # Load the file into the temporary environment
  loaded_names <- load(filename, envir = temp_env)

  # Return the object (first one if multiple)
  return(temp_env[[loaded_names[1]]])
}


#' Function to format predictions from Bivariate Discrete Time Framework model.
#' @description Function to format subject-specific joint predictions for longitudinal marker trajectory and terminal event probability based on the Bivariate Discrete Time Framework.
#'
#' @param obs.data Observed data.
#' @param pred.data Predicted data; predicted based on fitted Bivariate Discrete Time Framework model.
#'
#' @return Data frame with ID, Time, the observed longitudinal marker trajectory (Y_obs) and terminal event counting process (N_obs), and the predicted longitudinal marker trajectory (Y) and cumulative terminal event probability (cum.TEProb).
#' @export
formatPrediction <- function(obs.data,
                             pred.data) {
  obs.pred.data <- obs.data %>%
    dplyr::select(ID, Time,  Y, N) %>%
    rename(Y_obs = Y,
           N_obs = N) %>%
    right_join(pred.data, by = c("ID", "Time")) %>%
    group_by(ID) %>%
    arrange(Time) %>%
    mutate(lag.Prob.TE = c(0, na.omit(lag(Prob.TE))),
           Surv.TE = 1 - lag.Prob.TE,
           cum.Surv.TE = cumprod(Surv.TE),
           marg.Prob.TE = cum.Surv.TE * Prob.TE,
           cum.Prob.TE = cumsum(marg.Prob.TE)) %>%
    mutate(lag.Prob.TELower = c(0, na.omit(lag(Prob.TELower))),
           Surv.TELower = 1 - lag.Prob.TELower,
           cum.Surv.TELower = cumprod(Surv.TELower),
           marg.Prob.TELower = cum.Surv.TELower * Prob.TELower,
           cum.Prob.TELower = cumsum(marg.Prob.TELower)) %>%
    mutate(lag.Prob.TEUpper = c(0, na.omit(lag(Prob.TEUpper))),
           Surv.TEUpper = 1 - lag.Prob.TEUpper,
           cum.Surv.TEUpper = cumprod(Surv.TEUpper),
           marg.Prob.TEUpper = cum.Surv.TEUpper * Prob.TEUpper,
           cum.Prob.TEUpper = cumsum(marg.Prob.TEUpper))

    return(obs.pred.data)
}

#' Function to format data simulated according to Bivariate Discrete Time Framework.
#'
#' @param obs.data Observed data.
#'
#' @return Data frame with cumulative terminal event probability (cum.TEProb).
#' @export
formatSimulation <- function(obs.data) {
  data.cum.TE.prob <- obs.data %>%
    group_by(ID) %>%
    arrange(Time) %>%
    mutate(lag.TEProb = c(0, na.omit(lag(TEProb))),
           TESurv = 1 - lag.TEProb,
           cum.TESurv = cumprod(TESurv),
           marg.TEProb = cum.TESurv * TEProb,
           cum.TEProb = cumsum(marg.TEProb))

  return(data.cum.TE.prob)
}

# Read STAN results -------------------------------------------------------
#' Helper to load R STAN summary results based on posterior samples.
#'
#' @param scenario Scenario to be loaded (in two digit format, e.g. 01_Scenario).
#' @param run_on_date Date on which simulation was run.
#' @param R Number of repetitions run.
#'
#' @returns List of results.
#' @export
loadSTANsummaryresults <- function(scenario,
                                   run_on_date,
                                   R = NULL, read_R = NULL) {

  if (is.null(read_R)) {
    read_R <- seq(1, R)
  }

  ConvDiag_list <- list()
  QCI_list <- list()
  HPD_list <- list()

  j <- 1
  for(r in read_R) {

    filename <- paste0("/n/home04/sarmbruster/Packages/BivDiscTimeProcess/STAN/ClusterResults/",
                       run_on_date, "/", scenario,
                       "_ConvDiag_R", r, ".RData",
                       collapse = "")

    if (!file.exists(filename)) {
      print(paste0("File for repetition r=", r, " missing."))
      next
    }

    ConvDiag_list[[j]] <- loadRData(filename = filename)
    QCI_list[[j]] <- loadRData(paste0("/n/home04/sarmbruster/Packages/BivDiscTimeProcess/STAN/ClusterResults/",
                                      run_on_date, "/", scenario,
                                      "_QCI_R", r, ".RData",
                                      collapse = ""))
    HPD_list[[j]] <- loadRData(paste0("/n/home04/sarmbruster/Packages/BivDiscTimeProcess/STAN/ClusterResults/",
                                      run_on_date, "/", scenario,
                                      "_HPD_R", r, ".RData",
                                      collapse = ""))
    j <- j + 1
  }

  return(list(ConvDiag = rlist::list.rbind(ConvDiag_list),
              QCI = rlist::list.rbind(QCI_list),
              HPD = rlist::list.rbind(HPD_list)))
}


loadSTANnutsparam <- function(scenario,
                              run_on_date,
                              R = NULL, read_R = NULL) {

  if (is.null(read_R)) {
    read_R <- seq(1, R)
  }

  NutsParam_list <- list()
  j <- 1
  for(r in read_R) {

    filename <- paste0("/n/home04/sarmbruster/Packages/BivDiscTimeProcess/STAN/ClusterResults/",
                       run_on_date, "/", scenario,
                       "_NutsParam_R", r, ".RData",
                       collapse = "")

    if (!file.exists(filename)) {
      print(paste0("File for repetition r=", r, " missing."))
      next
    }

    NutsParam_list[[j]] <-  loadRData(filename = filename)
    j <- j + 1
  }

  return(list(NutsParam = rlist::list.rbind(NutsParam_list)))
}

loadSTANpostsamples <- function(scenario,
                                run_on_date,
                                R = NULL, read_R = NULL) {

  if (is.null(read_R)) {
    read_R <- seq(1, R)
  }

  PostDraws_list <- list()
  Inits_list <- list()
  j <- 1
  for(r in read_R) {

    filename <- paste0("/n/home04/sarmbruster/Packages/BivDiscTimeProcess/STAN/ClusterResults/",
                       run_on_date, "/", scenario,
                       "_PostDraws_R", r, ".RData",
                       collapse = "")

    if (!file.exists(filename)) {
      print(paste0("File for repetition r=", r, " missing."))
      next
    }

    PostDraws_list[[j]] <- loadRData(filename = filename) %>%
      as.data.frame() %>%
      mutate(Rep = r)
    Inits_list[[j]] <- loadRData(paste0("/n/home04/sarmbruster/Packages/BivDiscTimeProcess/STAN/ClusterResults/",
                                        run_on_date, "/", scenario,
                                        "_Inits_R", r, ".RData",
                                        collapse = "")) %>%
      mutate(Rep = r)

    j <- j + 1
  }

  return(list(PostDraws = rlist::list.rbind(PostDraws_list),
              Inits = rlist::list.rbind(Inits_list)))
}





# Operators ---------------------------------------------------------------
expit <- function(x) {
  exp(x) / (1 + exp(x))
}

logit <- function(x) {
  log(x / (1 - x))
}


# Outcomes ----------------------------------------------------------------
#' Function to estimate number of subjects at risk of terminal event.
#'
#' @param obs.data Observed data.
#'
#' @return Data frame recording the number of subjects at risk (n.risk) over time (Time).
#' @export
atRisk <- function(obs.data) {
  n.risk <- obs.data %>%
    group_by(Time) %>%
    reframe(n.risk = sum(N == 0)) %>%
    dplyr::select(Time, n.risk)

  return(n.risk)
}



