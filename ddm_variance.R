#' DDM (Drift Detection Method) for Normal Distribution Variance
#'
#' @description
#' Implements the Drift Detection Method (DDM) for detecting variance drift in normally
#' distributed data streams with known and constant mean. The method uses an Inverse-Gamma
#' conjugate prior for online Bayesian updating of variance, monitoring the posterior
#' mean plus standard deviation to signal potential concept drift.
#'
#' @details
#' The algorithm maintains the minimum value of (posterior mean + posterior standard deviation)
#' observed so far. When the current metric exceeds the minimum by a warning or drift
#' threshold, a warning or drift is signaled. Upon drift detection, the detector can be reset.
#'
#' @references
#' João Gama, Pedro Medas, Gladys Castillo, Pedro Pereira Rodrigues: Learning
#' with Drift Detection. SBIA 2004: 286-295
#'
#' @examples
#' \dontrun{
#' set.seed(15)
#' # Generate data stream with variance drift (1 -> 9)
#' mu <- 0
#' data_stream <- c(rnorm(500, mean = mu, sd = sqrt(1)),
#'                  rnorm(500, mean = mu, sd = sqrt(9)))
#'
#' # Initialize detector
#' detector <- DDMVariance$new(min_num_instances = 20, mu = mu)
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
DDMVariance <- R6::R6Class(
  "DDMVariance",
  public = list(
    #' @field min_instances Minimum number of instances required before drift detection begins.
    min_instances = NULL,
    
    #' @field warning_level Multiplier for the standard deviation to set the warning threshold.
    warning_level = NULL,
    
    #' @field drift_level Multiplier for the standard deviation to set the drift threshold.
    drift_level = NULL,
    
    #' @field mu Known constant mean of the normal distribution.
    mu = NULL,
    
    #' @field alpha_prior Shape parameter of the Inverse-Gamma prior.
    alpha_prior = NULL,
    
    #' @field beta_prior Scale parameter of the Inverse-Gamma prior.
    beta_prior = NULL,
    
    #' @field sample_count Counter for the number of samples processed.
    sample_count = NULL,
    
    #' @field current_alpha Current shape parameter of the Inverse-Gamma posterior.
    current_alpha = NULL,
    
    #' @field current_beta Current scale parameter of the Inverse-Gamma posterior.
    current_beta = NULL,
    
    #' @field posterior_mean Current posterior mean of the variance.
    posterior_mean = NULL,
    
    #' @field posterior_sd Current posterior standard deviation of the variance.
    posterior_sd = NULL,
    
    #' @field p_min Minimum recorded value of (posterior_mean + posterior_sd).
    p_min = NULL,
    
    #' @field s_min Standard deviation corresponding to the minimum metric.
    s_min = NULL,
    
    #' @field warning_detected Boolean indicating if a warning level has been reached.
    warning_detected = NULL,
    
    #' @field change_detected Boolean indicating if a drift has been detected.
    change_detected = NULL,
    
    #' @description
    #' Initializes the DDMVariance detector.
    #' @param min_num_instances Minimum number of samples required before starting drift detection.
    #' @param warning_level Threshold multiplier for setting a warning level (default 2.25).
    #' @param drift_level Threshold multiplier for setting the drift level (default 2.5).
    #' @param alpha_prior Shape parameter of Inverse-Gamma prior (default 2).
    #' @param beta_prior Scale parameter of Inverse-Gamma prior (default 1).
    #' @param mu Known constant mean of the normal distribution (default 0).
    initialize = function(min_num_instances = 20,
                          warning_level = 2.25,
                          drift_level = 2.5,
                          alpha_prior = 2,
                          beta_prior = 1,
                          mu = 0) {
      self$min_instances <- min_num_instances
      self$warning_level <- warning_level
      self$drift_level <- drift_level
      self$alpha_prior <- alpha_prior
      self$beta_prior <- beta_prior
      self$mu <- mu
      self$reset()
    },
    
    #' @description
    #' Resets the internal state of the DDMVariance detector.
    reset = function() {
      self$sample_count <- 0
      self$current_alpha <- self$alpha_prior
      self$current_beta <- self$beta_prior
      self$posterior_mean <- NA
      self$posterior_sd <- NA
      self$p_min <- Inf
      self$s_min <- Inf
      self$warning_detected <- FALSE
      self$change_detected <- FALSE
    },
    
    #' @description
    #' Adds a new data point to the detector, updates Bayesian statistics, and checks for warnings or drifts.
    #' @param x The new data point to be added.
    add_element = function(x) {
      self$sample_count <- self$sample_count + 1
      n <- self$sample_count
      
      # Squared deviation from known mean
      S <- (x - self$mu)^2
      
      # Bayesian update (Inverse-Gamma posterior)
      self$current_alpha <- self$current_alpha + 0.5
      self$current_beta <- self$current_beta + S / 2
      
      # Calculate posterior statistics
      if (self$current_alpha > 1) {
        self$posterior_mean <- self$current_beta / (self$current_alpha - 1)
      }
      if (self$current_alpha > 2) {
        self$posterior_sd <- sqrt(self$current_beta^2 / 
                                    ((self$current_alpha - 1)^2 * (self$current_alpha - 2)))
      }
      
      # DDM detection logic
      if (n >= self$min_instances && !is.na(self$posterior_mean) && !is.na(self$posterior_sd)) {
        current_metric <- self$posterior_mean + self$posterior_sd
        
        # Update minimum metric
        if (current_metric < self$p_min + self$s_min) {
          self$p_min <- self$posterior_mean
          self$s_min <- self$posterior_sd
        }
        
        # Check for warning or drift
        if (self$p_min != Inf && self$s_min != Inf) {
          deviation <- (current_metric - (self$p_min + self$s_min)) / self$s_min
          
          self$warning_detected <- (deviation > self$warning_level)
          self$change_detected <- (deviation > self$drift_level)
        }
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
    },
    
    #' @description
    #' Returns the current posterior mean estimate of the variance.
    #' @return Numeric value of posterior mean.
    get_posterior_mean = function() {
      return(self$posterior_mean)
    },
    
    #' @description
    #' Returns the current posterior standard deviation of the variance.
    #' @return Numeric value of posterior standard deviation.
    get_posterior_sd = function() {
      return(self$posterior_sd)
    }
  )
)
