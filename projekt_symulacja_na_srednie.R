library(parallel)
set.seed(67)

N <- 20
n <- 8
b <- n - 1 
alpha <- 0.05

bootstrap_sim <- function(X, X_dash, mu_N, N, n, b, alpha, B)
{
  boot_statistic <- numeric()
  
  for (j in 1:B)
  {
    index <- sample(c(1:n), b, replace = TRUE)
    X_b <- X[index]
    X_b_dash <- mean(X_b)
    boot_statistic[j] <- sqrt(1 - n / N) * (X_b_dash - X_dash) 
  }
  
  qboot <- quantile(boot_statistic, c(alpha / 2, 1 - alpha / 2), type = 1)
  I_low <- X_dash - qboot[[2]]
  I_up <- X_dash - qboot[[1]]
  I_length <- abs(I_up - I_low)
  Is_mu_N <- (mu_N <= I_up &&  mu_N >= I_low) 
  
  return(c(I_length, Is_mu_N))
}

one_sim <- function(i, N, n, b, alpha, distribution = "normal", m, B)
{
  if (distribution == "normal")
    Y <- rnorm(N, 0, 1)
  else
    Y <- rexp(N, rate = 1) - 1
  
  mu_N <- mean(Y)
  I_length <- numeric()
  Is_mu_N <- numeric()
  I_length_cr <- numeric()
  Is_mu_N_cr <- numeric()
  I_length_boot <- numeric()
  Is_mu_N_boot <- numeric()
  
  for (j in 1:m)
  {
    index <- sample(c(1:N), n)
    X <- Y[index]
    X_dash <- mean(X)
    s <- sd(X)
    
    I_low <- X_dash - qt(1 - alpha / 2, df = n - 1) * s / sqrt(n)
    I_up <- X_dash + qt(1 - alpha / 2, df = n - 1) * s / sqrt(n)
    I_length[j] <- abs(I_up - I_low)
    Is_mu_N[j] <- (mu_N <= I_up &&  mu_N >= I_low)
    
    I_low_cr <- 
      X_dash - qt(1 - alpha / 2, df = n - 1) * s / sqrt(n) * sqrt(1 - n / N)
    I_up_cr <- 
      X_dash + qt(1 - alpha / 2, df = n - 1) * s / sqrt(n) * sqrt(1 - n / N)
    I_length_cr[j] <- abs(I_up_cr - I_low_cr)
    Is_mu_N_cr[j] <- (mu_N <= I_up_cr &&  mu_N >= I_low_cr)
    
    boot_results <- bootstrap_sim(X, X_dash, mu_N, N, n, b, alpha = alpha,B = B)
    I_length_boot[j] <- boot_results[1]
    Is_mu_N_boot[j] <- boot_results[2]
  }
  
  I_length_mean <- mean(I_length)
  Is_mu_N_mean <- mean(Is_mu_N)
  I_length_mean_cr <- mean(I_length_cr)
  Is_mu_N_mean_cr <- mean(Is_mu_N_cr)
  I_length_mean_boot <- mean(I_length_boot)
  Is_mu_N_mean_boot <- mean(Is_mu_N_boot)
  results <- c(I_length_mean, Is_mu_N_mean,
               I_length_mean_cr, Is_mu_N_mean_cr,
               I_length_mean_boot, Is_mu_N_mean_boot)
  
  return(results)
}

simulation <- function(N, n, b, alpha = 0.05, distribution = "normal", 
                       M = 1000, m = 100, B = 1000)
{
  cores <- max(1, detectCores() - 1)
  cl <- makeCluster(cores)
  on.exit(stopCluster(cl))
  clusterExport(cl, c("bootstrap_sim", "one_sim"))
  clusterSetRNGStream(cl, 67)
  wyniki <- do.call(rbind, parLapply(cl, 1:M, one_sim, N = N, n = n, b = b, 
                                     alpha = alpha, distribution = distribution, 
                                     m = m, B = B))
  
  I_length_mean <- wyniki[, 1]
  Is_mu_N_mean <- wyniki[, 2]
  I_length_mean_cr <- wyniki[, 3]
  Is_mu_N_mean_cr <- wyniki[, 4]
  I_length_mean_boot <- wyniki[, 5]
  Is_mu_N_mean_boot <- wyniki[, 6]
  
  avg_I_length <- mean(I_length_mean)
  avg_Is_mu_N <- mean(Is_mu_N_mean)
  avg_I_length_cr <- mean(I_length_mean_cr)
  avg_Is_mu_N_cr <- mean(Is_mu_N_mean_cr)
  avg_I_length_boot <- mean(I_length_mean_boot)
  avg_Is_mu_N_boot <- mean(Is_mu_N_mean_boot)
  results <- c(avg_I_length, avg_Is_mu_N, 
               avg_I_length_cr, avg_Is_mu_N_cr,
               avg_I_length_boot, avg_Is_mu_N_boot)
  
  return(results)
}

results <- simulation(N, n, b)
results