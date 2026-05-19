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
    first_drift_point = NULL,  # 只存储第一次漂移的位置
    
    initialize = function(min_instances = 50,
                          warning_level = 2.0,
                          out_control_level = 3.0) {
      self$ddm <- DDMNormal$new(
        min_num_instances = min_instances,
        warning_level = warning_level,
        out_control_level = out_control_level
      )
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
      self$first_drift_point <- NULL  # 重置漂移点
      self$ddm$reset()
    },
    
    process_stream = function(x) {
      self$ddm$add_element(x)
      
      # 记录当前数据点
      new_row <- data.frame(
        index = length(self$results$index) + 1,
        value = x,
        type = "data_point",
        mean_estimate = ifelse(is.null(self$posterior_mean),
                               self$ddm$current_mean,
                               self$posterior_mean)
      )
      self$results <- rbind(self$results, new_row)
      
      # 检测到warning且未开始收集时触发
      if (self$ddm$detected_warning() && !self$collecting) {
        self$mu_prior <- self$ddm$current_mean
        self$tau2 <- self$ddm$current_variance
        self$collecting <- TRUE
        self$target_samples <- self$ddm$sample_count
        self$data_buffer <- numeric(0)
        
        # 记录warning点位置
        self$warning_points <- c(self$warning_points, length(self$results$index))
        
        self$results <- rbind(self$results, data.frame(
          index = length(self$results$index) + 1,
          value = self$mu_prior,
          type = "warning_detected",
          mean_estimate = self$mu_prior
        ))
      }
      
      # 检测到drift（仅记录第一次）
      if (self$ddm$detected_change() && is.null(self$first_drift_point)) {
        self$first_drift_point <- length(self$results$index)
      }
      
      # 收集数据
      if (self$collecting) {
        self$data_buffer <- c(self$data_buffer, x)
        if (length(self$data_buffer) >= self$target_samples) {
          self$bayesian_update()
          self$collecting <- FALSE
          
          # else 记录更新后的均值
          self$results <- rbind(self$results, data.frame(
            index = length(self$results$index) + 1,
            value = self$posterior_mean,
            type = "mean_estimate",
            mean_estimate = self$posterior_mean
          ))
        }
      }
    },
    
    bayesian_update = function() {
      data <- self$data_buffer
      n <- length(data) # 对于每一步更新后验计算区的长度和均值方差
      y_bar <- mean(data)
      variance_sample <- var(data)
      
      precision_prior <- 1/self$tau2
      precision_sample <- n/variance_sample
      self$posterior_mean <- (precision_prior*self$mu_prior + precision_sample*y_bar) /
        (precision_prior + precision_sample)
    }
  )
)

# 测试代码
set.seed(13)
data_stream <- c(rnorm(800, mean = 0), rnorm(900, mean = 3))

processor <- BayesianDDM$new()

# 处理数据流
for (i in seq_along(data_stream)) {
  processor$process_stream(data_stream[i])
}

# 获取结果数据
results <- processor$results
warning_points <- processor$warning_points
first_drift_point <- processor$first_drift_point  # 仅第一次漂移的位置

# 可视化
ggplot(results, aes(x = index)) +
  geom_point(aes(y = value, color = type), alpha = 0.6, size = 1) +
  geom_line(aes(y = mean_estimate), color = "black", linewidth = 0.7) +
  geom_vline(xintercept = 800, linetype = "dashed", color = "blue") +  # 实际变化点
  # 添加warning检测线（所有warning点）
  geom_vline(xintercept = warning_points, linetype = "dashed", color = "orange", linewidth = 0.7) +
  
  # 仅添加第一次漂移检测线
  {if (!is.null(first_drift_point)) 
    geom_vline(xintercept = first_drift_point, linetype = "dashed", color = "red", linewidth = 0.7)
  } +
  
  scale_color_manual(
    values = c("data_point" = "grey60",
               "mean_estimate" = "black"),
    labels = c("数据点", "均值估计")
  ) +
  labs(title = "                          贝叶斯DDM监测系统",
       subtitle = "             黑色实线表示均值估计，蓝色、橙色、红色虚线分别表示
                        实际分布变化点、检测到警告点位置和漂移点位置",
       x = "数据索引",
       y = "观测值/估计值",
       color = "图例") +
  theme_minimal() +
  theme(legend.position = "bottom",
        plot.subtitle = element_text(color = "gray40"))
value <- results$mean_estimate[1250] # 最后的后验均值估计结果