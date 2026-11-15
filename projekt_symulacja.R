N <- 20
n <- 8
b <- n - 1 
alpha <- 0.05

bootstrap_sim <- function(X, X_dash, mu_N, N, n, b, alpha = 0.05, B = 200)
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

simulation <- function(N, n, alpha = 0.05, distribution = "normal", M = 100, m = 100)
{
  I_length_mean <- numeric()
  Is_mu_N_mean <- numeric()
  I_length_mean_boot <- numeric()
  Is_mu_N_mean_boot <- numeric()
  
  for(i in 1:M)
  {
    Y <- rnorm(N, 0, 1)
    mu_N <- mean(Y)
    I_length <- numeric()
    Is_mu_N <- numeric()
    I_length_boot <- numeric()
    Is_mu_N_boot <- numeric()     
    
    for (j in 1:m)
    {
      index <- sample(c(1:N), n)
      X <- Y[index]
      X_dash <- mean(X)
      s <- sd(X)
      I_low <- X_dash - qt(1-alpha/2, df = n-1) * s / sqrt(n)
      I_up <- X_dash + qt(1-alpha/2, df = n-1) * s / sqrt(n)
      I_length[j] <- abs(I_up - I_low)
      Is_mu_N[j] <- (mu_N <= I_up &&  mu_N >= I_low)
      
      boot_results <- bootstrap_sim(X, X_dash, mu_N, N, n, b)
      I_length_boot[j] <- boot_results[1]
      Is_mu_N_boot[j] <- boot_results[2]
    }
    
    I_length_mean[i] <- mean(I_length)
    Is_mu_N_mean[i] <- mean(Is_mu_N)
    
    I_length_mean_boot[i] <- mean(I_length_boot)
    Is_mu_N_mean_boot[i] <- mean(Is_mu_N_boot)
  }
  
  avg_I_length <- mean(I_length_mean)
  avg_Is_mu_N <- mean(Is_mu_N_mean)
  
  avg_I_length_boot <- mean(I_length_mean_boot)
  avg_Is_mu_N_boot <- mean(Is_mu_N_mean_boot)
  
  return(c(avg_I_length, avg_Is_mu_N, avg_I_length_boot, avg_Is_mu_N_boot))
}

simulation(N, n, alpha)
