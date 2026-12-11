# Purpose: Wrapper for interpolation function.
# Updated: 2022-08-20

#' Interpolate
#' 
#' Linearly interpolates between each subject's measurements.
#' At recorded times on the output grid, the recorded values are retained.
#' Between two observations, the interpolated value is missing if either
#' observation has a missing value.
#'
#' @section Notes:
#' The output grid includes each subject's recorded end-of-follow-up time.
#' Include time zero in `grid` when using the result as input to `AURMC()`.
#'  
#' @param data Data.frame.
#' @param grid Grid of unique points at which to interpolate.
#' @param idx_name Name of column containing a unique subject index.
#' @param status_name Name of column containing the status. Must be coded as 0
#'   for censoring, 1 for a measurement, 2 for death. Each subject should have
#'   an observation-terminating event, either censoring or death.
#' @param rm_na If TRUE, drop rows with missing values, except for the
#'   baseline row (when on the grid) and the recorded end-of-follow-up row.
#' @param time_name Name of column containing the observation time.
#' @param value_name Name of the column containing the measurement.
#' @return A data.frame containing subject index, status, time, and the
#'   interpolated value.
#' @examples
#' example_data <- data.frame(
#'   idx = c(1, 1, 2, 2),
#'   status = c(1, 0, 1, 2),
#'   time = c(0, 1, 0, 1),
#'   value = c(0, 1, 0, -1)
#' )
#' Interpolate(example_data, grid = c(0, 0.5, 1))
#' @export 
Interpolate <- function(
  data,  
  grid, 
  idx_name = "idx",
  status_name = "status",
  rm_na = TRUE,
  time_name = "time",
  value_name = "value"
) {
  if (!is.numeric(grid) || length(grid) == 0 || anyNA(grid) ||
      any(!is.finite(grid)) || any(grid < 0)) {
    stop("`grid` must contain finite, non-negative numeric values.", call. = FALSE)
  }
  
  # Format input data.
  data <- data %>%
    dplyr::rename(
      idx = {{idx_name}},
      status = {{status_name}},
      time = {{time_name}},
      value = {{value_name}}
    )

  ValidateCoreInput(data, check_arm = FALSE)
  
  # Encode subject identifiers and order records chronologically.
  original_idx <- unique(data$idx)
  data <- PrepareEstimatorInput(data)
  InputCheck(data, check_arm = FALSE)
  
  # Prepared records are ordered by subject and then time.
  last_times <- data$time[!duplicated(data$idx, fromLast = TRUE)]
  grid <- c(grid, last_times)
  grid <- sort(unique(grid))
  
  # Interpolate to grid.
  interpolated <- InterpolateR(
    grid = grid,
    idx = data$idx,
    status = data$status,
    time = data$time,
    value = data$value
  )
  
  # Retain the recorded endpoint even when its outcome is missing. Rows
  # after follow-up share its status, so identify the endpoint by exact time.
  if (rm_na) {
    endpoint <- last_times[interpolated$idx]
    keep <- !is.na(interpolated$value) | interpolated$time == 0 | interpolated$time == endpoint
    interpolated <- interpolated[keep, , drop = FALSE]
    rownames(interpolated) <- NULL
  }
  
  # Restore original index.
  interpolated$idx <- original_idx[as.integer(interpolated$idx)]
  
  return(interpolated)
}
