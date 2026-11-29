
wilcoxon_test <- function(D)
{
  n <- length(D)
  W_plus <- sum(rank(abs(D)) * (D > 0))
  A <- abs(W_plus - n * (n+1) / 4)
  return(A)
}


wilcoxon_calibration <- function(N, n, M = 50000, alpha = alpha)
{
  
  candidates <- seq(0, n * (n+1) / 4 + 0.5, by = 0.5)
  
  sim_A <- replicate(M, { 
    Y <- rnorm(N, 0, 1)
    mu_N <- mean(Y)
    index <- sample.int(N, n, replace = F)
    D <- Y[index] - mu_N
    return(wilcoxon_test(D))
  })
  
  rejectection_rate <- vapply(candidates, function(cutoff) 
  {
    mean(sim_A >= cutoff)
  }, numeric(1))
  
  selected <- which(rejectection_rate <= alpha)[1]

  return(list(cutoff = candidates[selected], level = rejectection_rate[selected]))
}


tests_sim <- function(N, n, delta, m, alpha = 0.05, mu_zero = 0, distribution = "normal", M_cal = 50000)
{
  q <- qt(1 - alpha / 2, df = n - 1)
  fpc <- sqrt(1 - n / N)
  
  count_class <- numeric(length(delta))
  count_fpc <- numeric(length(delta))
  
  
  if (distribution == "exponential")
  {
    
    for(j in 1:m)
    {
      Y <- rexp(N, 1) - 1
      mu_N <- mean(Y)
      index <- sample.int(N, n, replace = FALSE)
      
      X <- Y[index] - mu_N
      se <- sd(X) / sqrt(n)
      
      X_dash <- mean(X) + mu_zero + delta
      
      T.class <- (X_dash - mu_zero) / se
      T.fpc <- (X_dash - mu_zero) / (se * fpc)
      
      count_class <- count_class + (abs(T.class) > q)
      count_fpc <- count_fpc + (abs(T.fpc) > q)
      
    }
    
    results <- data.frame(delta = delta,
                          T.class_power = count_class / m,
                          T.fpc_power = count_fpc / m)
    
  } else
  {
    count_wxn <- numeric(length(delta))
    calibration <- wilcoxon_calibration(N, n, M = M_cal, alpha = alpha)
    cutoff <- calibration$cutoff
    cat("Wilcoxon cutoff:", calibration$cutoff, "level:", calibration$level, "\n")
    
    for(j in 1:m)
    {
      Y <- rnorm(N, 0, 1)
      mu_N <- mean(Y)
      index <- sample.int(N, n, replace = FALSE)
      
      X <- Y[index] - mu_N
      se <- sd(X) / sqrt(n)
      
      X_dash <- mean(X) + mu_zero + delta
      
      T.class <- (X_dash - mu_zero) / se
      T.fpc <- (X_dash - mu_zero) / (se * fpc)
      
      count_class <- count_class + (abs(T.class) > q)
      count_fpc <- count_fpc + (abs(T.fpc) > q)
      W <- vapply(delta, function(d) wilcoxon_test(X + d), numeric(1))
      count_wxn <- count_wxn + (W >= cutoff)
    
      
    }
    
    results <- data.frame(delta = delta,
                          T.class_power = count_class / m,
                          T.fpc_power = count_fpc / m,
                          W_power = count_wxn / m)
    
  }
  
  return(results)
}


set.seed(123)
delta <- c(-1, -0.5, 0, 0.5, 1)

results_normal_N_10 <- tests_sim(N=10, n = 8, delta = delta, m = 50000)
results_normal_N_40 <- tests_sim(N=40, n = 8, delta = delta, m = 50000)
results_normal_N_80 <- tests_sim(N=80, n = 8, delta = delta, m = 50000)
results_normal_N_160 <- tests_sim(N=160, n = 8, delta = delta, m = 50000)
results_normal_N_1000 <- tests_sim(N=1000, n = 8, delta = delta, m = 50000)

results_normal_N_10
results_normal_N_40
results_normal_N_80
results_normal_N_160
results_normal_N_1000

results_exp_N_10 <- tests_sim(N=10, n = 8, delta = delta, m = 50000, distribution = "exponential")
results_exp_N_40 <- tests_sim(N=40, n = 8, delta = delta, m = 50000, distribution = "exponential")
results_exp_N_80 <- tests_sim(N=80, n = 8, delta = delta, m = 50000, distribution = "exponential")
results_exp_N_160 <- tests_sim(N=160, n = 8, delta = delta, m = 50000, distribution = "exponential")
results_exp_N_1000 <- tests_sim(N=1000, n = 8, delta = delta, m = 50000, distribution = "exponential")

results_exp_N_10
results_exp_N_40
results_exp_N_80
results_exp_N_160
results_exp_N_1000































