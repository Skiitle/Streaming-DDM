#' DDM (Drift Detection Method) for Normal Distribution Mean
#'
#' @description
#' Implements the Drift Detection Method (DDM) for detecting mean drift in normally distributed
#' data streams with known and constant variance. The method monitors the running mean and
#' its standard error, signaling potential concept drift when the mean increases significantly.
#'
#' @details
#' The algorithm maintains the minimum value of (mean + standard error) observed so far.
#' When the current (mean + standard error) exceeds the minimum by a warning or drift
#' threshold (multiplier of the standard deviation), a warning or drift is signaled.
#' This implementation is adapted from the classical DDM by Gama et al. (2004) for
#' normally distributed data.
#'
#' @references
#' João Gama, Pedro Medas, Gladys Castillo, Pedro Pereira Rodrigues: Learning
#' with Drift Detection. SBIA 2004: 286-295
#'
#' @examples
#' \dontrun{
#' set.seed(13)
#' # Generate data stream with mean drift (0 -> 3)
#' data_stream <- c(rnorm(800, mean = 0), rnorm(400, mean = 3))
#'
#' # Initialize detector
#' detector <- DDMNormal$new(min_num_instances = 30)
#'
#' # Process stream
#' for (x in data_stream) {
#'   detector$add_element(x)
#'   if (detector$detected_change()) {
#'     print(paste("Drift detected at sample", detector$sample_count))
#'     break
#'   }
#' }
#' }
#'
#' @import R6
#' @export
DDMNormal <- R6::R6Class(
  "DDMNormal",
  public = list(
    #' @field min_instances Minimum number of instances required before drift detection begins.
    min_instances = NULL,
    
    #' @field warning_level Multiplier for the standard deviation to set the warning threshold.
    warning_level = NULL,
    
    #' @field out_control_level Multiplier for the standard deviation to set the drift threshold.
    out_control_level = NULL,
    
    #' @field sample_count Counter for the number of samples processed.
    sample_count = NULL,
    
    #' @field current_mean Current estimated mean of the data stream.
    current_mean = NULL,
    
    #' @field M2 Auxiliary variable for online variance calculation (Welford's algorithm).
    M2 = NULL,
    
    #' @field current_variance Current estimated variance of the data stream.
    current_variance = NULL,
    
    #' @field mean_std_min Minimum recorded value of (mean + standard error).
    mean_std_min = NULL,
    
    #' @field mean_min Minimum recorded mean.
    mean_min = NULL,
    
    #' @field mean_std_min_value Standard error corresponding to the minimum mean.
    mean_std_min_value = NULL,
    
    #' @field change_detected Boolean indicating if a drift has been detected.
    change_detected = NULL,
    
    #' @field warning_detected Boolean indicating if a warning level has been reached.
    warning_detected = NULL,
    
    #' @description
    #' Initializes the DDMNormal detector.
    #' @param min_num_instances Minimum number of samples required before starting drift detection.
    #' @param warning_level Threshold multiplier for setting a warning level (default 2.0, 95% CI).
    #' @param out_control_level Threshold multiplier for setting the drift level (default 3.0, 99% CI).
    initialize = function(min_num_instances = 30,
                          warning_level = 2.0,
                          out_control_level = 3.0) {
      self$min_instances <- min_num_instances
      self$warning_level <- warning_level
      self$out_control_level <- out_control_level
      self$reset()
    },
    
    #' @description
    #' Resets the internal state of the DDMNormal detector.
    reset = function() {
      self$sample_count <- 0
      self$current_mean <- 0
      self$M2 <- 0
      self$current_variance <- 0
      self$mean_std_min <- Inf
      self$mean_min <- Inf
      self$mean_std_min_value <- Inf
      self$change_detected <- FALSE
      self$warning_detected <- FALSE
    },
    
    #' @description
    #' Adds a new data point to the detector, updates statistics, and checks for warnings or drifts.
    #' @param x The new data point to be added.
    add_element = function(x) {
      if (self$change_detected) self$reset()
      
      self$sample_count <- self$sample_count + 1
      n <- self$sample_count
      
      # Online mean update (Welford's algorithm)
      delta <- x - self$current_mean
      self$current_mean <- self$current_mean + delta / n
      delta2 <- x - self$current_mean
      self$M2 <- self$M2 + delta * delta2
      
      # Online variance update
      self$current_variance <- if (n >= 2) self$M2 / (n - 1) else 0
      
      # Standard error of the mean
      mean_std <- if (n == 0) 0 else sqrt(self$current_variance / n)
      
      # Track minimum of (mean + standard error)
      current_mean_plus_std <- self$current_mean + mean_std
      if (current_mean_plus_std < self$mean_std_min) {
        self$mean_std_min <- current_mean_plus_std
        self$mean_min <- self$current_mean
        self$mean_std_min_value <- mean_std
      }
      
      # Check for warning or drift
      if (n >= self$min_instances) {
        warn_threshold <- self$mean_min + self$warning_level * self$mean_std_min_value
        drift_threshold <- self$mean_min + self$out_control_level * self$mean_std_min_value
        
        self$warning_detected <- self$current_mean > warn_threshold
        self$change_detected <- self$warning_detected && (self$current_mean > drift_threshold)
      }
    },
    
    #' @description
    #' Returns whether a warning level has been reached.
    #' @return Logical value indicating warning status.
    detected_warning = function() {
      return(self$warning_detected)
    },
    
    #' @description
    #' Returns whether a drift has been detected.
    #' @return Logical value indicating drift detection status.
    detected_change = function() {
      return(self$change_detected)
    }
  )
)