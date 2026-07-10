

#' Function to format observed data to use in JointDiscTimeFramework R package
#'
#' @description
#' This function formats observed data to long format with terminal event counting process over a discrete time partition to be used with function from the JointDiscTimeFramework R package.
#'
#' @param obs.data Observed data frame.
#' @param var.names List with elements Time with variable name for time variable, ID with variable name for patient identifier, Y for variable name of longitudinal marker, and either TE.Time for variable name of time-to-terminal-event or TE.N for variable name of terminal event counting process. If not relevant, set to NULL.
#' @param partition.length Length of discrete time partition; set to NULL if Time variable already in terms of discrete time partition.
#' @param lag1.included Logical indicating if lag 1 longitudinal marker values should be included.
#'
#' @returns Formatted data set with column Time for discrete time partition, ID for patient identifier, Y for longitudinal trajectory and Y_lag for lagged trajectory (if included), and N for terminal event counting process, as well as other columns included in initial observed dataset (unchanged).
#' @export
#'
BivDiscTime_FormatObsData <- function (obs.data, var.names, partition.length, lag1.included)
{
  Time <- var.names$Time
  ID <- var.names$ID
  Y <- var.names$Y
  TE.Time <- var.names$TE.Time
  TE.N <- var.names$TE.N
  rename_map <- c(Y = Y, ID = ID)
  data <- obs.data %>% rename(!!!rename_map)

  if (!is.null(partition.length)) {
    data <- data %>% mutate(Time = ceiling(all_of(Time)/partition.length)) %>%
      group_by(ID, Time) %>% mutate(Y = mean(Y)) %>% ungroup() %>%
      distinct()
  } else {
    data <- data %>% rename(`:=`("Time", !!sym(Time)))
  }
  if (!is.null(TE.N)) {
    formatted.data <- data %>% rename(`:=`("N", !!sym(TE.N))) %>%
      group_by(ID) %>% arrange(Time, .group = TRUE) %>%
      mutate(Y = ifelse(N == 1, NA, Y)) %>% ungroup()
  } else {
    if (!is.null(partition.length)) {
      data <- data %>% mutate(TE.Time = ceiling(all_of(TE.Time)/partition.length))
    } else {
      data <- data %>% mutate(`:=`("TE.Time", !!sym(TE.Time)))
    }
    data <- data %>% mutate(anyN = ifelse(is.na(TE.Time),
                                          0, 1)) %>%
      group_by(ID) %>%
      mutate(delta.Time = TE.Time - Time,
             TE.Time = ifelse(delta.Time == min(delta.Time),
                              TE.Time, NA)) %>%
      ungroup() %>%
      select(-delta.Time)

    cols <- colnames(data)[!(colnames(data) %in% c("Time",
                                                   "TE.Time"))]

    data <- gather(data, key = "TimeType", value = "Time",
                   -all_of(cols)) %>%
      filter(!is.na(Time)) %>%
      mutate(N = ifelse(anyN == 1 & TimeType == "TE.Time", 1, 0),
             Y = ifelse(N == 1, NA, Y)) %>%
      select(-c("TimeType", "anyN")) %>%
      distinct()
  }
  if (lag1.included) {
    data <- data %>% group_by(ID) %>% arrange(Time, .group = TRUE) %>%
      mutate(Y_lag = lag(Y)) %>% ungroup()
  }
  data <- data %>%
    ungroup() %>%
    arrange(Time,
            ID, .group = FALSE)
  return(data)
}
