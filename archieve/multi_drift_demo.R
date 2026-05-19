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
    drift_points = numeric(),  # 存储所有漂移点位置
    reset_threshold = 0.5,     # 方差小于此值时触发重置
    
    initialize = function(min_instances = 50,
                          warning_level = 2.0,
                          out_control_level = 3.0,
                          reset_threshold = 0.5) {
      self$ddm <- DDMNormal$new(
        min_num_instances = min_instances,
        warning_level = warning_level,
        out_control_level = out_control_level
      )
      self$reset_threshold <- reset_threshold
      self$reset()
    },
    
    reset = function() {
      self$collecting <- FALSE
      self$target_samples <- 0
      self$data_buffer <- numeric(0)
      self$tau2 <- NULL
      self$posterior_mean <- NULL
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
        self$mu_prior <- ifelse(is.null(self$posterior_mean), 
                                self$ddm$current_mean, 
                                self$posterior_mean)
        self$tau2 <- self$ddm$current_variance
        self$collecting <- TRUE
        self$target_samples <- self$ddm$sample_count
        self$data_buffer <- numeric(0)
        
        # 记录warning点
        self$warning_points <- c(self$warning_points, length(self$results$index))
        
        self$results <- rbind(self$results, data.frame(
          index = length(self$results$index) + 1,
          value = self$mu_prior,
          type = "warning_detected",
          mean_estimate = self$mu_prior
        ))
      }
      
      # 检测到drift
      if (self$ddm$detected_change()) {
        self$drift_points <- c(self$drift_points, length(self$results$index))
        
        # 记录drift点
        self$results <- rbind(self$results, data.frame(
          index = length(self$results$index) + 1,
          value = ifelse(is.null(self$posterior_mean),
                         self$ddm$current_mean,
                         self$posterior_mean),
          type = "drift_detected",
          mean_estimate = ifelse(is.null(self$posterior_mean),
                                 self$ddm$current_mean,
                                 self$posterior_mean)
        ))
        
        # 重置检测器，使用后验均值作为新的先验
        if (!is.null(self$posterior_mean)) {
          self$mu_prior <- self$posterior_mean
        }
        self$reset()
      }
      
      # 收集数据
      if (self$collecting) {
        self$data_buffer <- c(self$data_buffer, x)
        if (length(self$data_buffer) >= self$target_samples) {
          self$bayesian_update()
          self$collecting <- FALSE
          
          # 如果方差足够小，则更新先验并重置
          if (self$tau2 < self$reset_threshold) {
            self$mu_prior <- self$posterior_mean
            self$reset()
          }
          
          # 记录更新后的均值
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
      n <- length(data)
      y_bar <- mean(data)
      variance_sample <- var(data)
      
      precision_prior <- 1/self$tau2
      precision_sample <- n/variance_sample
      self$posterior_mean <- (precision_prior*self$mu_prior + precision_sample*y_bar) /
        (precision_prior + precision_sample)
      self$tau2 <- 1/(precision_prior + precision_sample)  # 更新方差
    }
  )
)

# 测试代码 - 模拟三段概念漂移
set.seed(13)
data_stream <- c(
  rnorm(500, mean = 0),    # 第一阶段
  rnorm(500, mean = 3),    # 第二阶段
  rnorm(500, mean = 6),   # 第三阶段
  rnorm(500, mean = 9)   # 第四阶段
)

processor <- BayesianDDM$new(reset_threshold = 0.3)

# 处理数据流
for (i in seq_along(data_stream)) {
  processor$process_stream(data_stream[i])
}

# 获取结果数据
results <- processor$results
warning_points <- processor$warning_points
drift_points <- processor$drift_points

# Create a phase indicator that matches the length of results
phase_indicator <- factor(rep(1:4, each=500)[1:nrow(results)])#这里nrow(results)=2006，因此最后的点为NA

# 可视化
ggplot(results, aes(x = index)) +
  geom_point(aes(y = value, color = phase_indicator), alpha = 0.6, size = 1) +
  geom_line(aes(y = mean_estimate), color = "black", linewidth = 0.7) +
  
  # 标记实际变化点
  geom_vline(xintercept = c(500, 1000, 1500), linetype = "dashed", color = "blue") +
  
  # 标记检测到的warning点
  geom_vline(xintercept = warning_points, linetype = "dashed", color = "orange") +
  
  
  # 添加图例说明
  annotate("text", x = max(results$index)*0.7, y = max(results$value), 
           label = "蓝色虚线: 实际变化点", color = "blue", hjust = 0) +
  annotate("text", x = max(results$index)*0.7, y = max(results$value)*0.9, 
           label = "橙色虚线: 警告点", color = "orange", hjust = 0) +
  
  
  labs(title = "贝叶斯DDM监测系统（支持多段概念漂移检测）",
       subtitle = "黑色实线表示均值估计，不同颜色表示不同阶段数据",
       x = "数据索引",
       y = "观测值/估计值",
       color = "数据阶段") +
  theme_minimal() +
  theme(legend.position = "bottom",
        plot.subtitle = element_text(color = "gray40"))