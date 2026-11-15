bootstrap_sim <- function(X, X_dash, mu_N, N, n, b, alpha = 0.05, B = 1000)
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


N <- 20
n <- 8
alpha <- 0.05

Y <- rnorm(N, 0, 1)
mu_N <- mean(Y)
index <- sample(c(1:N), n)
X <- Y[index]
X_dash <- mean(X)

b <- n - 1
bootstrap_sim(X, X_dash, mu_N, N, n, b)
