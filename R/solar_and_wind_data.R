
#' Solar and Wind Data
#'
#' A multivariate time-series dataset containing electricity market prices and renewable
#' energy production for a small-scale energy system in Portugal, together with the corresponding timestamps.
#'
#' @format A multivariate time series with 20348 observations and 4 variables, with a
#' 15 minute frequency:
#' \describe{
#'   \item{Time}{Date and time of each observation, recorded at
#'   15-minute intervals. Each timestamp is stored as POSIXct, with format YYYY-MM-DD HH:MM:SS.}
#'   \item{Price}{Electricity market price (EUR/MWh).}
#'   \item{Solar}{Solar generation (MWh).}
#'   \item{Wind}{Wind generation (MWh).}
#' }
#'
#' @details
#' The dataset covers the period from February 1, 2025,
#' to August 31, 2025, at 15-minute intervals.
#'
#' Electricity prices at each time point were obtained from OMIE and are used
#' without modification. Solar and wind production data were
#' obtained from the ENTSO-E Transparency Platform, using the
#' Actual Generation per Production Type dataset for Portugal.
#' The original production values, expressed in Megawatt (MW), were scaled
#' according to the relative installed capacities of the original
#' generation data and the smaller farm. The resulting values
#' were then converted to energy, expressed in Megawatt-hour (MWh), for each
#' 15-minute interval.
#'
#' @source
#' OMIE (Iberian Energy Market Operator): \url{https://www.omie.es/}
#'
#' ENTSO-E Transparency Platform: \url{https://transparency.entsoe.eu/}
#'
#' @name solar_and_wind_data
#' @docType data
NULL
