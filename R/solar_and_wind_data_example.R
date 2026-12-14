
#' Solar and Wind Data for a small example
#'
#' A subset of the solar and wind dataset containing one day
#' of observations at 15-minute intervals.
#'
#' @format A multivariate time series with 96 observations and 4 variables, with a
#' 15 minute frequency:
#' \describe{
#'   \item{Time}{Date and time of each observation, recorded at
#'   15-minute intervals. Each timestamp is stored as POSIXct, with format YYYY-MM-DD HH:MM:SS.}
#'   \item{Price}{Electricity market price (EUR/MWh).}
#'   \item{Solar}{Solar generation (MWh).}
#'   \item{Wind}{Wind generation (MWh).}
#' }
#'
#' @source Original dataset: \code{solar_and_wind_data}.
"solar_and_wind_data_example"
