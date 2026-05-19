library(ggplot2)
library(R6)

BayesianDDM <- R6::R6Class(
  "BayesianDDM",
  public = list(
    ddm = NULL,
    collecting = FALSE,
    target_samples = 0,
    data_buffer = NULL,
    mu_prior = NULL,
    kappa_prior = 10,
    posterior_mean = NULL,
    tau2 = NULL,
    results = data.frame(),
    warning_points = numeric(),
    first_drift_point = NULL,
    method = "npriori",  # 替换参数为 npriori
    
    initialize = function(min_instances = 50,
                          warning_level = 2.0,
                          out_control_level = 3.0,
                          method = "npriori") {  # 替换参数为 npriori
      self$ddm <- DDMNormal$new(
        min_num_instances = min_instances,
        warning_level = warning_level,
        out_control_level = out_control_level
      )
      self$method <- method
      self$reset()
    },
    
    reset = function() {
      self$collecting <- FALSE
      self$target_samples <- 0
      self$data_buffer <- numeric(0)
      self$mu_prior <- NULL
      self$kappa_prior <- NULL
      self$tau2 <- NULL
      self$posterior_mean <- NULL
      self$results <- data.frame(
        index = integer(),
        value = numeric(),
        type = character(),
        mean_estimate = numeric()
      )
      self$warning_points <- numeric()
      self$first_drift_point <- NULL
      self$ddm$reset()
    },
    
    process_stream = function(x) {
      self$ddm$add_element(x)
      
      new_row <- data.frame(
        index = length(self$results$index) + 1,
        value = x,
        type = "data_point",
        mean_estimate = ifelse(is.null(self$posterior_mean),
                               self$ddm$current_mean,
                               self$posterior_mean)
      )
      self$results <- rbind(self$results, new_row)
      
      if (self$ddm$detected_warning() && !self$collecting) {
        self$mu_prior <- self$ddm$current_mean
        self$tau2 <- self$ddm$current_variance
        self$collecting <- TRUE
        self$target_samples <- self$ddm$sample_count
        self$data_buffer <- numeric(0)
        
        self$warning_points <- c(self$warning_points, length(self$results$index))
      }
      
      if (self$ddm$detected_change() && is.null(self$first_drift_point)) {
        self$first_drift_point <- length(self$results$index)
      }
      
      if (self$collecting) {
        self$data_buffer <- c(self$data_buffer, x)
        if (self$method == "npriori") {  # 替换为 npriori
          
          if (length(self$data_buffer) >= self$target_samples) {
            self$bayesian_update()
            self$collecting <- FALSE
            
            self$results <- rbind(self$results, data.frame(
              index = length(self$results$index) + 1,
              value = self$posterior_mean,
              type = "mean_estimate",
              mean_estimate = self$posterior_mean
            ))
          }
        } else if (self$method == "priori") {  # 替换为 priori
          if (length(self$data_buffer) == 1) {
            self$mu_prior <- 10
            self$tau2 <- 1
            self$posterior_mean <- x
          } else {
            self$bayesian_update()
          }
          # 记录每个数据点的更新
          self$results <- rbind(self$results, data.frame(
            index = length(self$results$index) + 1,
            value = self$posterior_mean,
            type = "mean_estimate_priori",  # 替换为 mean_estimate_priori
            mean_estimate = self$posterior_mean
          ))
        }
      }
    },
    
    bayesian_update = function() {
      if (self$method == "npriori") {  # 替换为 npriori
        data <- self$data_buffer
        n <- length(data)
        y_bar <- mean(data)
        variance_sample <- var(data)
        
        precision_prior <- 1 / self$tau2
        precision_sample <- n / variance_sample
        self$posterior_mean <- (precision_prior * self$mu_prior + precision_sample * y_bar) /
          (precision_prior + precision_sample)
      } else if (self$method == "priori") {  # 替换为 priori
        x <- tail(self$data_buffer, 1)
        data_variance <- self$ddm$current_variance
        data_precision <- 1 / data_variance
        prior_precision <- 1 / self$tau2
        
        posterior_precision <- prior_precision + data_precision
        self$posterior_mean <- (prior_precision * self$mu_prior + data_precision * x) / posterior_precision
        
        self$mu_prior <- self$posterior_mean
        self$tau2 <- 1 / posterior_precision
      }
    }
  )
)

# 测试代码
set.seed(13)
data_stream <- c(rnorm(800, mean = 0), rnorm(800, mean = 3))

# npriori 方法
processor_npriori <- BayesianDDM$new(method = "npriori")
# priori 方法
processor_priori <- BayesianDDM$new(method = "priori")

# 处理数据流
for (i in seq_along(data_stream)) {
  processor_npriori$process_stream(data_stream[i])
  processor_priori$process_stream(data_stream[i])
}

# 合并结果
results_npriori <- processor_npriori$results
results_priori <- processor_priori$results

results_combined <- rbind(
  transform(results_npriori, method = "Npriori"),
  transform(results_priori, method = "Priori")
)

# 可视化
ggplot(results_combined, aes(x = index, color = method)) +
  geom_point(aes(y = value, color = type), alpha = 0.6, size = 1) +
  geom_line(aes(y = mean_estimate, linetype = method), color = "black", size = 0.7) +
  geom_vline(xintercept = 800, linetype = "dashed", color = "blue") +
  geom_vline(xintercept = processor_npriori$warning_points, linetype = "dashed", color = "orange", size = 0.7) +
  geom_vline(xintercept = processor_npriori$first_drift_point, linetype = "dashed", color = "red", size = 0.7) +
  coord_cartesian(xlim=c(700,900)) +
  scale_color_manual(
    values = c("data_point" = "grey60"
    ),
    labels = c("数据点")
  ) +
  scale_linetype_manual(values = c("Npriori" = "solid", "Priori" = "dotted")) +
  labs(title = "贝叶斯DDM方法对比",
       subtitle = "蓝色、橙色、红色虚线分别表示实际漂移点位置、警告点位置和漂移点位置",
       x = "数据索引",
       y = "观测值/估计值",
       color = "图例",
       linetype = "方法") +
  theme_minimal() +
  theme(legend.position = "bottom",
        plot.subtitle = element_text(color = "gray40"))
