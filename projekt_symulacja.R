library(parallel)
set.seed(67)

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

one_sim <- function(N, n, b, alpha, distribution, B)
{
  if (distribution == "normal")
    Y <- rnorm(N, 0, 1)
  else
    Y <- rexp(N, rate = 1) - 1
  
  mu_N <- mean(Y)
  index <- sample(c(1:N), n)
  X <- Y[index]
  X_dash <- mean(X)
  s <- sd(X)
  
  I_low <- X_dash - qt(1 - alpha / 2, df = n - 1) * s / sqrt(n)
  I_up <- X_dash + qt(1 - alpha / 2, df = n - 1) * s / sqrt(n)
  I_length <- abs(I_up - I_low)
  Is_mu_N <- (mu_N <= I_up &&  mu_N >= I_low)
  
  I_low_cr <- 
    X_dash - qt(1 - alpha / 2, df = n - 1) * s / sqrt(n) * sqrt(1 - n / N)
  I_up_cr <- 
    X_dash + qt(1 - alpha / 2, df = n - 1) * s / sqrt(n) * sqrt(1 - n / N)
  I_length_cr <- abs(I_up_cr - I_low_cr)
  Is_mu_N_cr <- (mu_N <= I_up_cr &&  mu_N >= I_low_cr)
  
  boot_results <- bootstrap_sim(X, X_dash, mu_N, N, n, b, alpha = alpha, B = B)
  I_length_boot <- boot_results[1]
  Is_mu_N_boot <- boot_results[2]

  results <- c(I_length, Is_mu_N, 
               I_length_cr, Is_mu_N_cr, 
               I_length_boot, Is_mu_N_boot)
  
  return(results)
}

simulation <- function(cl, N, n, alpha = 0.05, distribution = "normal", 
                       M = 10000, B = 1000)
{
  b <- n - 1
  wyniki <- do.call(rbind, parLapply(cl, 1:M, one_sim, N = N, n = n, b = b, 
                           alpha = alpha, distribution = distribution, B = B))
  
  avg_I_length <- mean(wyniki[, 1])
  avg_Is_mu_N <- mean(wyniki[, 2])
  avg_I_length_cr <- mean(wyniki[, 3])
  avg_Is_mu_N_cr <- mean(wyniki[, 4])
  avg_I_length_boot <- mean(wyniki[, 5])
  avg_Is_mu_N_boot <- mean(wyniki[, 6])
  results <- c(avg_I_length, avg_Is_mu_N, avg_I_length_cr, avg_Is_mu_N_cr,
               avg_I_length_boot, avg_Is_mu_N_boot)
  
  return(results)
}


N <- seq(10, 100, by = 10)
n <- seq(0.2, 0.8, by = 0.2)
alpha <- 0.05
distribution = "normal"

cores <- max(1, detectCores() - 1)
cl <- makeCluster(cores)
on.exit(stopCluster(cl))
clusterExport(cl, c("bootstrap_sim", "one_sim"))
clusterSetRNGStream(cl, 67)

vectors_array <- array(NA, c(length(N), length(n), 6))
t_diff_length_matrix <- matrix(0, nrow = length(N), ncol = length(n))
t_diff_mu_matrix <- matrix(0, nrow = length(N), ncol = length(n))
tb_diff_length_matrix <- matrix(0, nrow = length(N), ncol = length(n))
tb_diff_mu_matrix <- matrix(0, nrow = length(N), ncol = length(n))

for (i in 1:length(N)) {
  for (j in 1:length(n)) {
    results <- simulation(cl, N[i], round(n[j] * N[i]), alpha, distribution)
    vectors_array[i, j, ] <- results
    t_diff_length_matrix[i, j] <- results[3] - results[1]
    t_diff_mu_matrix[i, j] <- results[4] - results[2]
    tb_diff_length_matrix[i, j] <- results[3] - results[5]
    tb_diff_mu_matrix[i, j] <- results[4] - results[6]
  }
}

stopCluster(cl)

results = c(t_diff_length_matrix, t_diff_mu_matrix, 
            tb_diff_length_matrix, tb_diff_mu_matrix)
res_name = c("t_diff_length_matrix", 't_diff_mu_matrix', 
            "tb_diff_length_matrix", "tb_diff_mu_matrix")
write.csv2(vectors_array, file = 
             file.path("wyniki", "vectors_array.csv"), row.names = FALSE)
for (i in 1:4) {
  df <- as.data.frame(results[i])
  colnames(df) <- round(n[j] * N[i])
  cbind(N, df)
  write.csv2(df, file = 
             file.path("wyniki", paste(res_name[i], ".csv")), row.names = FALSE)
}
