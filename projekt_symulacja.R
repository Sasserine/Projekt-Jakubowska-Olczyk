N <- 20
n <- 2
alpha <- 0.05

simulation <- function(N, n, alpha = 0.05, distribution = "normal", M = 100, m = 1000)
{
  I_length_mean <- numeric()
  Is_mu_N_mean <- numeric()
  
  for(i in 1:M)
  {
    Y <- rnorm(N, 0, 1)
    mu_N <- mean(Y)
    I_length <- numeric()
    Is_mu_N <- numeric()
    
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
    }
    I_length_mean[i] <- mean(I_length)
    Is_mu_N_mean[i] <- mean(Is_mu_N)
    
  }
  avg_I_length <- mean(I_length_mean)
  avg_Is_mu_N <- mean(Is_mu_N_mean)
  
  return(c(avg_I_length, avg_Is_mu_N))
}

simulation(N, n, alpha)
