library(ggplot2)

# 生成模拟数据
set.seed(15)
n <- 3000
mu <- 0
mu1 <- 5
mu2 <- 10
mu3 <- 15
true_sigma2 <- c(rep(1, 1000), rep(5, 1000), rep(15, 1000))
x <- c(rnorm(1000, mean = mu1, sd = sqrt(1)),
       rnorm(1000, mean = mu2, sd = sqrt(5)),
       rnorm(1000, mean = mu3, sd = sqrt(15)))

# 初始化贝叶斯参数
alpha_prior <- 2
beta_prior <- 1

# DDM参数
ddm_params <- list(
  min_num_instances = 20,      # 最小实例数
  warning_level = 2.25,        # 警告阈值
  drift_level = 2.5,           # 漂移阈值
  min_stable_period = 30,      # 稳定期要求
  detection_start = 100        # 从100点开始检测
)

# 初始化存储
results <- data.frame(
  n = 1:n,
  true_sigma2 = true_sigma2,
  posterior_mean = numeric(n),
  posterior_sd = numeric(n),
  ddm_warning = logical(n),
  ddm_drift = logical(n),
  drift_reset = logical(n)
)

# 状态变量
current_alpha <- alpha_prior
current_beta <- beta_prior
p_min <- Inf
s_min <- Inf
stable_count <- 0

# 逐点更新
for (i in 1:n) {
  if (i <= 1000){
    mu <- mu1
  } else if (i <= 2000) {
    mu <- mu2
  } else {
    mu <- mu3
  }
  S_i <- (x[i] - mu)^2
  
  if (i == 1 || results$drift_reset[i-1]) {
    current_alpha <- alpha_prior + 0.5
    current_beta <- beta_prior + S_i/2
  } else {
    current_alpha <- current_alpha + 0.5
    current_beta <- current_beta + S_i/2
  }
  
  post_mean <- current_beta/(current_alpha - 1)
  post_sd <- sqrt(current_beta^2/((current_alpha - 1)^2 * (current_alpha - 2)))
  
  results$posterior_mean[i] <- post_mean
  results$posterior_sd[i] <- post_sd
  results$ddm_warning[i] <- FALSE
  results$ddm_drift[i] <- FALSE
  results$drift_reset[i] <- FALSE
  
  # DDM检测逻辑
  if (i >= ddm_params$detection_start && i >= ddm_params$min_num_instances) {
    current_metric <- post_mean + post_sd
    
    # 更新最小值跟踪
    if (stable_count > ddm_params$min_stable_period) {
      if (current_metric < p_min + s_min) {
        p_min <- post_mean
        s_min <- post_sd
        stable_count <- 0
      }
    } else {
      stable_count <- stable_count + 1
    }
    
    # 检查阈值
    if (p_min != Inf && s_min != Inf) {
      deviation <- (current_metric - (p_min + s_min))/s_min
      
      # 警告信号
      if (deviation > ddm_params$warning_level) {
        results$ddm_warning[i] <- TRUE
        cat(sprintf("警告信号 at n=%d (当前估计: %.2f, 阈值: %.2f)\n",
                    i, post_mean, p_min + ddm_params$warning_level * s_min))
      }
      
      # 漂移信号
      if (deviation > ddm_params$drift_level) {
        results$ddm_drift[i] <- TRUE
        results$drift_reset[i] <- TRUE
        cat(sprintf("漂移检测 at n=%d (当前估计: %.2f, 真实值: %d)\n",
                    i, post_mean, true_sigma2[i]))
        
        # 重置状态
        p_min <- Inf
        s_min <- Inf
        stable_count <- 0
      }
    }
  }
}

# 可视化
drift_points <- which(results$ddm_drift)
warning_points <- which(results$ddm_warning)

ggplot(results, aes(x = n)) +
  geom_point(aes(y = true_sigma2, color = "真实方差"), size = 1, alpha = 0.3) +
  geom_line(aes(y = posterior_mean, color = "均值估计"), linewidth = 1) +
  geom_vline(xintercept = c(100, 1000, 2000), linetype = "dashed", color = "blue") +
  # 标记警告和漂移点
  geom_point(data = results[warning_points, ],
             aes(y = posterior_mean, shape = "警告"), color = "orange", size = 2) +
  geom_point(data = results[drift_points, ],
             aes(y = posterior_mean, shape = "漂移"), color = "red", size = 3) +
  # 添加检测起始标记
  annotate("text", x = 100, y = 13, label = "开始检测", color = "blue", hjust = -0.1) +
  labs(
    title = "DDM漂移检测",
    subtitle = paste("检测到", length(warning_points), "次警告，",
                     length(drift_points), "次漂移"),
    x = "数据点序号",
    y = "方差估计",
    color = "图例",
    shape = "检测信号"
  ) +
  scale_color_manual(
    values = c("真实方差" = "gray", "均值估计" = "green")
  ) +
  scale_shape_manual(
    values = c("警告" = 16, "漂移" = 17)
  ) +
  theme_minimal() +
  ylim(0, 20) +
  annotate("text", x = 500, y = 18, label = "真实方差=1", color = "blue") +
  annotate("text", x = 1500, y = 18, label = "真实方差=5", color = "blue") +
  annotate("text", x = 2500, y = 18, label = "真实方差=15", color = "blue")