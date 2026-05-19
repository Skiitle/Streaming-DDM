# 定义改进的 BayesianDDM 类
BayesianDDM <- R6::R6Class(
  "BayesianDDM",
  public = list(
    ddm = NULL,           # DDM 检测器实例
    collecting = FALSE,   # 是否处于数据收集状态
    target_samples = 0,   # 目标收集样本数
    data_buffer = NULL,   # 数据缓冲区
    mu_prior = NULL,      # 先验均值
    kappa_prior = NULL,   # 先验样本量
    alpha_prior = NULL,   # 逆伽马形状参数
    beta_prior = NULL,    # 逆伽马尺度参数
    posterior_mean = NULL,# 后验均值
    posterior_var = NULL, # 后验方差
    
    initialize = function(min_instances = 30, 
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
      self$alpha_prior <- NULL
      self$beta_prior <- NULL
      self$posterior_mean <- NULL
      self$posterior_var <- NULL
      self$ddm$reset()
    },
    
    process_stream = function(data_stream) {
      for (x in data_stream) {
        self$ddm$add_element(x)
        
        # 检测到warning且未开始收集时触发
        if (self$ddm$detected_warning() && !self$collecting) {
          # 记录触发warning时的参数
          n_prior <- self$ddm$sample_count
          mu_prior <- self$ddm$current_mean
          var_prior <- self$ddm$current_variance
          
          # 设置正态-逆伽马先验参数
          self$mu_prior <- mu_prior
          self$kappa_prior <- n_prior
          self$alpha_prior <- (n_prior - 1) / 2  # 对应样本方差自由度
          self$beta_prior <- var_prior * (n_prior - 1) / 2
          
          # 开始收集接下来的n_prior个样本
          self$collecting <- TRUE
          self$target_samples <- n_prior
          self$data_buffer <- numeric(0)
          
          cat(sprintf("\n[状态] 检测到警告! 开始收集接下来的 %d 个数据点...\n", n_prior))
        }
        
        # 收集数据并检查是否完成
        if (self$collecting) {
          self$data_buffer <- c(self$data_buffer, x)
          if (length(self$data_buffer) >= self$target_samples) {
            self$bayesian_update()
            break  # 更新后停止处理
          }
        }
      }
    },
    
    bayesian_update = function() {
      data <- self$data_buffer
      n <- length(data)
      y_bar <- mean(data)
      sum_sq <- sum((data - y_bar)^2)
      
      # 贝叶斯参数更新公式
      kappa_n <- self$kappa_prior + n
      mu_n <- (self$kappa_prior * self$mu_prior + n * y_bar) / kappa_n
      alpha_n <- self$alpha_prior + n / 2
      beta_n <- self$beta_prior + 0.5 * sum_sq + 
        (self$kappa_prior * n * (y_bar - self$mu_prior)^2) / (2 * kappa_n)
      
      # 计算后验统计量
      self$posterior_mean <- mu_n
      self$posterior_var <- beta_n / (alpha_n - 1)  # 逆伽马期望
      
      # 打印结果
      cat(sprintf(
        "[结果] 贝叶斯更新完成 (使用 %d 个新样本)\n后验均值: %.3f\n后验方差: %.3f\n",
        n, self$posterior_mean, self$posterior_var
      ))
    }
  )
)

# 测试代码
set.seed(13)
data_stream <- c(rnorm(800, mean = 0), rnorm(2000, mean = 3)) # 前800旧分布，后800新分布

processor <- BayesianDDM$new(
  min_instances = 350,
  warning_level = 2.0,
  out_control_level = 3.0
)

processor$process_stream(data_stream)

# 输出最终结果
if (!is.null(processor$posterior_mean)) {
  cat("\n最终参数估计:\n")
  cat(sprintf("均值: %.3f ± %.3f\n",
              processor$posterior_mean,
              sqrt(processor$posterior_var/(processor$kappa_prior + processor$target_samples))))
      cat(sprintf("方差: %.3f\n", processor$posterior_var))
} else {
  cat("\n未检测到足够变化进行更新\n")
}