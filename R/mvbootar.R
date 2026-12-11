
#' Multivariate Moving Block Bootstrap with Acceptance-Rejection Sampling
#'
#' Generates Moving Block Bootstrap samples from a complex, unknown, parent
#' multivariate distribution via an acceptance-rejection mechanism.
#' Generated bootstrap samples preserve the autocorrelation, the
#' cross-correlation, and the covariance structure of the original multivariate
#' time series.
#'
#'
#' @param data A numeric data frame or matrix containing the observed multivariate
#'   time series. Rows represent observations and columns represent variables.
#' @param bootstrap_method A character string specifying the bootstrap method:
#'   \code{"cases"} applies the Moving Block Bootstrap directly to the observed
#'   data; \code{"residuals"} applies it to residuals calculated as the
#'   difference between the observed and fitted values, then reconstructs
#'   candidate samples by adding the bootstrapped residuals to the fitted values.
#'   Default is \code{"cases"}.
#' @param fitted A numeric data frame or matrix containing the fitted values
#' from objects returned by modeling functions. Only required and considered
#' when \code{bootstrap_method = "residuals"}. It must have the same
#' dimension as \code{data}.
#' @param mode A character string specifying the sampling mode:
#'   \code{"accepted"} generates samples until the requested number of
#'   accepted samples is obtained or the maximum candidates limit is reached
#'   (\code{max_candidates}); \code{"candidates"} generates a fixed number of candidates
#'   and returns the accepted subset. Default is \code{"candidates"}.
#' @param block_length A positive integer specifying the length of each block in
#'   the Moving Block Bootstrap procedure.
#' @param n_samples A positive integer specifying the target number of
#'   accepted samples in \code{"accepted"} mode, or the number of candidates
#'   to generate in \code{"candidates"} mode.
#' @param max_lag A positive integer specifying the maximum lag used to
#'   compare autocorrelation function (ACF) and cross-correlation function (CCF).
#'   Default is 24 (hourly time series).
#' @param epsilon_acf A non-negative numeric value specifying the maximum
#'   accepted Mean Absolute Error between original and candidate ACF values.
#'   Default is 0.05.
#' @param epsilon_ccf A non-negative numeric value specifying the maximum
#'   accepted Mean Absolute Error between original and candidate CCF values.
#'   Default is 0.05.
#' @param epsilon_cov A non-negative numeric value specifying the maximum
#'   accepted relative Frobenius norm difference between the original and
#'   candidate covariance matrices. Default is 0.05.
#' @param max_candidates A positive integer specifying the maximum number of
#'   candidates to generate in \code{"accepted"} mode. Default is 10000.
#' @param seasonal_period Integer specifying the seasonal period used in the
#'   STL decomposition when \code{bootstrap_method = "cases"}.
#'   The default is 24 (hourly time series).
#' @param s.window Seasonal window parameter passed to \code{stats::stl()}
#'   when \code{bootstrap_method = "cases"}. Default is "periodic".
#' @param robust Logical. If TRUE, robust STL decomposition is used when
#'   \code{bootstrap_method = "cases"}. Default is TRUE.
#' @param limits An optional named list specifying lower and upper admissible bounds
#' for each selected variables. Each element must be a numeric vector of length two,
#' containing the lower and upper limits, respectively. Variables not
#' specified in the list are assumed unrestricted, with default limits of
#' \code{-Inf} and \code{Inf}. Candidates violating any specified limits
#' are rejected before the acceptance-rejection criteria are evaluated.
#' Defaults to \code{NULL}, meaning that no interval restrictions are applied.
#' @param condition An optional user-defined function used to impose additional
#' conditional restrictions on bootstrap samples. The function must accept
#' the candidate bootstrap sample as its first argument and return the modified
#' candidate. The default is \code{NULL}, meaning no additional restrictions are
#' applied.
#' @param ... Additional arguments passed to the function specified in \code{condition}.
#'
#'
#' @return A list containing:
#' \describe{
#'   \item{samples}{A three-dimensional array containing accepted samples.
#'   Its dimensions are observations, variables, and accepted samples.}
#'   \item{diagnostics}{A data frame containing the discrepancy measures
#'   and acceptance decision for every generated candidate.}
#'   \item{n_candidates}{The total number of candidates generated.}
#'   \item{n_accepted}{The number of accepted samples.}
#'   \item{acceptance_rate}{The proportion of generated candidates accepted.}
#'   \item{bootstrap_method}{The bootstrap method used: \code{"cases"} or \code{"residuals"}.}
#'   \item{mode}{The sampling mode used: \code{"accepted"} or \code{"candidates"}.}
#'   \item{reached_target}{A logical value indicating whether the requested
#'   number of accepted samples was obtained. Returned only when \code{mode = "accepted"}.}
#' }
#'
#' @examples
#' data("solar_and_wind_data")
#' series <- solar_and_wind_data[, c("Price", "Solar", "Wind")]
#'
#' result <- mvbootar(
#'   data = series,
#'   mode = "candidates",
#'   block_length = 16,
#'   n_samples = 100,
#'   max_lag = 96,
#'   epsilon_acf = 0.4,
#'   epsilon_ccf = 0.4,
#'   epsilon_cov = 0.4
#' )
#'
#'
#' @export
#'
#' @importFrom stats acf ccf cov
#' @importFrom utils combn
#'
#' @references Lahiri, S. N. (2013). Resampling methods for dependent data. Springer Science & Business Media.
#'
#' Shumway, R. H., & Stoffer, D. S. (2006). Time series analysis and its applications: with R examples. New York, NY: Springer New York.

mvbootar <- function(data, bootstrap_method = "cases", fitted = NULL, mode = "candidates", block_length, n_samples, max_lag = 24, epsilon_acf = 0.05,
                     epsilon_ccf = 0.05, epsilon_cov = 0.05, max_candidates = 10000, seasonal_period=24, s.window="periodic", robust=TRUE,
                     limits = NULL, condition = NULL, ...) {

  ###### Input check ######
  # Validate data
  if (!is.data.frame(data) && !is.matrix(data)) {
    stop("'data' must be a data frame or a matrix.")
  }

  if (is.data.frame(data) &&
      !all(vapply(data, is.numeric, logical(1)))) {
    stop("All variables in 'data' must be numeric.")
  }

  if (is.matrix(data) && !is.numeric(data)) {
    stop("'data' must be a numeric matrix.")
  }

  data <- as.matrix(data)

  n <- nrow(data)
  p <- ncol(data)

  if (nrow(data) < 2) {
    stop("'data' must contain at least two observations.")
  }

  if (ncol(data) < 2) {
    stop("'data' must contain at least two variables.")
  }

  if (any(!is.finite(data))) {
    stop("'data' must not contain NA, NaN, or infinite values.")
  }

  # Validate bootstrap method
  bootstrap_method <- match.arg(
    bootstrap_method,
    choices = c("cases", "residuals")
  )

  # Validate fitted values for residual bootstrap
  if (bootstrap_method == "residuals") {

    if (is.null(fitted)) {
      stop("'fitted' must be supplied for residual bootstrap.")
    }

    if (!is.data.frame(fitted) && !is.matrix(fitted)) {
      stop("'fitted' must be a data frame or a matrix.")
    }

    if (is.data.frame(fitted) &&
        !all(vapply(fitted, is.numeric, logical(1)))) {
      stop("'fitted' must contain only numeric variables.")
    }

    if (is.matrix(fitted) && !is.numeric(fitted)) {
      stop("'fitted' must be a numeric matrix.")
    }

    fitted <- as.matrix(fitted)

    if (!identical(dim(data), dim(fitted))) {
      stop("'data' and 'fitted' must have the same dimensions.")
    }

    if (!is.null(colnames(data)) &&
        !is.null(colnames(fitted)) &&
        !identical(colnames(data), colnames(fitted))) {
      stop("'data' and 'fitted' must have the same variable names and order.")
    }

    if (any(!is.finite(fitted))) {
      stop("'fitted' must not contain NA, NaN, or infinite values.")
    }
  }

  # Validate chosen mode
  mode <- match.arg(mode, choices = c("accepted", "candidates"))

  # Validate block length
  if (length(block_length) != 1 || !is.numeric(block_length) || !is.finite(block_length) || block_length < 1 || block_length != floor(block_length)) {
    stop("'block_length' must be a positive integer.")
  }

  if (block_length > nrow(data)) {
    stop("'block_length' cannot exceed the number of observations.")
  }

  # Validate number of samples
  if (length(n_samples) != 1 || !is.numeric(n_samples) || !is.finite(n_samples) || n_samples < 1 || n_samples != floor(n_samples)) {
    stop("'n_samples' must be a positive integer.")
  }

  # Validate maximum lag
  if (length(max_lag) != 1 || !is.numeric(max_lag) || !is.finite(max_lag) || max_lag < 1 || max_lag != floor(max_lag)) {
    stop("'max_lag' must be a positive integer.")
  }

  if (max_lag >= nrow(data)) {
    stop("'max_lag' must be smaller than the number of observations.")
  }

  # Validate thresholds
  thresholds <- c(epsilon_acf, epsilon_ccf, epsilon_cov)

  if (any(!is.finite(thresholds)) ||
      any(thresholds < 0)) {
    stop("All thresholds must be finite and non-negative.")
  }

  if (any(lengths(list(epsilon_acf, epsilon_ccf, epsilon_cov)) != 1)) {
    stop("Each threshold must be a single number.")
  }

  # Validate maximum candidates
  if (length(max_candidates) != 1 || !is.numeric(max_candidates) || !is.finite(max_candidates) || max_candidates < 1 || max_candidates != floor(max_candidates)) {
    stop("'max_candidates' must be a positive integer.")
  }

  # Validate seasonal period for cases bootstrap
  if (bootstrap_method == "cases") {
    if (length(seasonal_period) != 1 ||
        !is.numeric(seasonal_period) ||
        !is.finite(seasonal_period) ||
        seasonal_period < 2 ||
        seasonal_period != floor(seasonal_period)) {
      stop("'seasonal_period' must be an integer greater than 1.")
    }

    if (n <= 2 * seasonal_period) {
      stop("'data' must contain more than two seasonal periods for STL decomposition.")
    }
  }

  # Validate interval restrictions
  limits_matrix <- NULL
  if (!is.null(limits)) {

    if (!is.list(limits)) {
      stop("'limits' must be a named list.")
    }

    if (is.null(names(limits)) || any(names(limits) == "")) {
      stop("'limits' must be a named list with variable names.")
    }

    if (anyDuplicated(names(limits))) {
      stop("'limits' must not contain duplicated variable names.")
    }

    if (any(!names(limits) %in% colnames(data))) {
      stop("Names in 'limits' must correspond to columns in 'data'.")
    }

    # Initialize unrestricted limits for all variables
    limits_matrix <- matrix(
      c(-Inf, Inf),
      nrow = p,
      ncol = 2,
      byrow = TRUE,
      dimnames = list(colnames(data), c("lower", "upper"))
    )

    # Apply restrictions to specified variables
    for (variable in names(limits)) {

      current_limits <- limits[[variable]]

      if (length(current_limits) != 2 ||
          !is.numeric(current_limits) ||
          anyNA(current_limits) ||
          any(is.nan(current_limits)) ||
          current_limits[1] > current_limits[2]) {
        stop("Each element of 'limits' must contain two valid numeric values: lower and upper.")
      }

      limits_matrix[variable, ] <- current_limits
    }
  }

  # Validate conditioning series
  if (!is.null(condition)) {

    if (!is.function(condition)) {
      stop("'condition' must be a function.")
    }

  }


  ###### Sampling data #####
  variables <- colnames(data)

  if (bootstrap_method == "cases") {
    # STL decomposition of each variable
    decompositions <- lapply(seq_len(p), function(j) {
      stats::stl(stats::ts(data[, j], frequency = seasonal_period),s.window = s.window,robust = robust)
    })

    # Extract trend component
    trend <- do.call(cbind, lapply(decompositions, function(x) {
      as.numeric(x$time.series[, "trend"])
    }))

    # Extract seasonal component
    seasonal <- do.call(cbind, lapply(decompositions, function(x) {
      as.numeric(x$time.series[, "seasonal"])
    }))

    # Extract remainder component
    remainder <- do.call(cbind, lapply(decompositions, function(x) {
      as.numeric(x$time.series[, "remainder"])
    }))

    colnames(trend) <- variables
    colnames(seasonal) <- variables
    colnames(remainder) <- variables

    # Reconstruction component
    reconstruction <- trend + seasonal


  } else {

    reconstruction <- data
    remainder <- data - fitted

  }


  ###### Reference metrics for the original data ######
  # Autocorrelation
  acf_original <- lapply(seq_len(ncol(data)), function(j) {
    as.numeric(acf(data[, j],lag.max = max_lag,plot = FALSE)$acf)[-1]
  })

  names(acf_original) <- colnames(data)

  # Cross-correlation
  variable_pairs <- combn(seq_len(ncol(data)), 2, simplify = FALSE)

  ccf_original <- lapply(variable_pairs, function(pair) {
    as.numeric(ccf(data[, pair[1]],data[, pair[2]],lag.max = max_lag,plot = FALSE)$acf)
  })

  names(ccf_original) <- vapply(variable_pairs, function(pair) {
    paste(colnames(data)[pair], collapse = "_vs_")
  }, character(1))

  # Covariance matrix
  covariance_original <- cov(data)

  ###### Generate Bootstrap samples ######
  target_candidates <- if (mode == "candidates") {
    n_samples
  } else {
    max_candidates
  }

  accepted_samples <- array(
    NA_real_,
    dim = c(n, p, n_samples),
    dimnames = list(
      Time = NULL,
      Variable = colnames(data),
      Scenario = paste0("Sample_", seq_len(n_samples))
    )
  )

  # Number of overlapping blocks available
  n_possible_blocks <- n - block_length + 1

  # Number of blocks needed to construct one candidate
  n_blocks_needed <- ceiling(n / block_length)

  diagnostics <- data.frame(
    Scenario = integer(),
    ACF_MAE = numeric(),
    CCF_MAE = numeric(),
    Covariance_Error = numeric(),
    Accepted = logical()
  )

  n_accepted <- 0L
  n_generated <- 0L

  while (n_generated < target_candidates &&
         (mode == "candidates" || n_accepted < n_samples)) {

    n_generated <- n_generated + 1L

    # Select shared block indices for all variables
    block_starts <- sample(
      seq_len(n_possible_blocks),
      size = n_blocks_needed,
      replace = TRUE
    )

    new_remainder <- do.call(
      rbind,
      lapply(block_starts, function(start) {
        remainder[start:(start + block_length - 1), ,drop = FALSE]
      })
    )

    new_remainder <- new_remainder[seq_len(n), ,drop = FALSE]

    candidate <- reconstruction + new_remainder

    # Apply conditioning rule
    if (!is.null(condition)) {
      candidate <- condition(candidate, ...)
    }

    # First check interval restrictions
    interval_valid <- TRUE

    if (!is.null(limits_matrix)) {

      interval_valid <- all(vapply(seq_len(p), function(j) {

        all(candidate[, j] >= limits_matrix[j, "lower"] &
              candidate[, j] <= limits_matrix[j, "upper"])

      }, logical(1)))

    }

    # NEW: Discard candidate if it violates interval restrictions
    if (!interval_valid) {
      next
    }


    # Candidate ACF
    acf_candidate <- lapply(seq_len(p), function(j) {
      as.numeric(acf(candidate[, j], lag.max = max_lag,
                     plot = FALSE)$acf)[-1]
    })

    acf_mae <- mean(abs(
      unlist(acf_original) - unlist(acf_candidate)
    ))

    # Candidate CCF
    ccf_candidate <- lapply(variable_pairs, function(pair) {
      as.numeric(ccf(candidate[, pair[1]], candidate[, pair[2]],
                     lag.max = max_lag, plot = FALSE)$acf)
    })

    ccf_mae <- mean(abs(
      unlist(ccf_original) - unlist(ccf_candidate)
    ))

    # Candidate covariance
    covariance_candidate <- cov(candidate)

    numerator <- norm(
      covariance_candidate - covariance_original,
      type = "F"
    )

    denominator <- norm(covariance_original, type = "F")

    covariance_error <- if (denominator > 0) {
      numerator / denominator
    } else if (numerator == 0) {
      0
    } else {
      Inf
    }

    # Apply all three acceptance criteria
    accepted <- acf_mae <= epsilon_acf &&
      ccf_mae <= epsilon_ccf &&
      covariance_error <= epsilon_cov

    diagnostics[n_generated, ] <- list(
      n_generated,
      acf_mae,
      ccf_mae,
      covariance_error,
      accepted
    )

    # Store accepted candidates, up to the requested number
    if (accepted && n_accepted < n_samples) {
      n_accepted <- n_accepted + 1L
      accepted_samples[, , n_accepted] <- candidate
    }
  }

  ###### Remove unused array slots ######
  if (n_accepted == 0) {
    accepted_samples <- accepted_samples[, , 0, drop = FALSE]
  } else {
    accepted_samples <- accepted_samples[, ,
                                         seq_len(n_accepted), drop = FALSE]
  }

  ###### Return results ######
  result <- list(
    samples = accepted_samples,
    diagnostics = diagnostics,
    n_candidates = n_generated,
    n_accepted = n_accepted,
    acceptance_rate = if (n_generated > 0) {
      sum(diagnostics$Accepted) / n_generated
    } else {
      0
    },
    bootstrap_method = bootstrap_method,
    mode = mode
  )
  if (mode == "accepted") {
    result$reached_target <- n_accepted >= n_samples
  }

  return(result)
}
