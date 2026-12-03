library(parallel)
library(ggplot2)
library(gridExtra)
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

one_sim <- function(i, N, n, b, alpha, distribution, m, B)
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
    
    I_low_cr <- X_dash - qt(1 - alpha / 2, df = n - 1) * s / sqrt(n) * sqrt(1 - n / N)
    I_up_cr <- X_dash + qt(1 - alpha / 2, df = n - 1) * s / sqrt(n) * sqrt(1 - n / N)
    I_length_cr[j] <- abs(I_up_cr - I_low_cr)
    Is_mu_N_cr[j] <- (mu_N <= I_up_cr &&  mu_N >= I_low_cr)
    
    boot_results <- bootstrap_sim(X, X_dash, mu_N, N, n, b, alpha = alpha, B = B)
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

simulation <- function(cl, N, n, alpha = 0.05, distribution = "normal", M = 1000, m = 100, B = 1000)
{
  b <- n - 1
  wyniki <- do.call(rbind, parLapply(cl, 1:M, one_sim, N = N, n = n, b = b, alpha = alpha, distribution = distribution, m = m, B = B))
  colnames(wyniki) <- c("dlugosc_t", "pokrycie_t", "dlugosc_cr", "pokrycie_cr", "dlugosc_boot", "pokrycie_boot")
  return(wyniki)
}



cores <- max(1, detectCores() - 1)
dir.create("wyniki/srednie", showWarnings = FALSE, recursive = TRUE)
hist_name <- c("Rozkład średniej długości klasycznego przedziału\n tStudenta po m losowaniach",
               "Rozkład średniego prawdopodobieństwa pokrycia\n klasycznego przedziału tStudenta po m losowaniach",
               "Rozkład średniej długości przedziału tStudenta\n z poprawką po m losowaniach",
               "Rozkład średniego prawdopodobieństwa pokrycia\n przedziału tStudenta z poprawką po m losowaniach",
               "Rozkład średniej długości przedziału\n bootstrapowego po m losowaniach",
               "Rozkład średniego prawdopodobieństwa pokrycia\n przedziału bootstrapowego po m losowaniach")
hist_xlab <- rep(c("Średnia długość przedziału", "Średnie prawdopodobieństwo pokrycia"), 3)
box_name <- c("Średnia długość przedziału\n po m losowaniach", "Średnie prawdopodobieństwo pokrycia przedziału\n po m losowaniach")
box_ylab <- c("Średnia długość przedziału", "Średnie prawdopodobieństwo pokrycia")
methods<- c("t", "t z poprawką", "bootstrap")
prob_plots <- list()
leng_plots <- list()
index_plot <- 1


N <- c(10, 30, 50)
n_percent <- c(0.2, 0.6)
alpha <- 0.05


distribution = "normal"

cl <- makeCluster(cores)
clusterExport(cl, c("bootstrap_sim", "one_sim"))
clusterSetRNGStream(cl, 67)
for (i in 1:length(N)) {
  for (j in 1:length(n_percent)) {
    index_hist <- 1
    p_hist <- list()
    title <- paste0("Rozkład normalny")
    n <- round(n_percent[j] * N[i])
    results <- simulation(cl, N[i], n, alpha, distribution)
    write.csv2(results, file = file.path("wyniki/srednie", paste0("srednie_", N[i], "_", n_percent[j], ".csv")), row.names = FALSE)
    
    for (k in 1:6) {
      df <- data.frame(values = results[, k])
      p_hist[[index_hist]] <- ggplot(df, aes(x = values)) +
        geom_histogram(bins = 30, fill = "pink", color = "deeppink3") +
        labs(x = hist_xlab[k], y = "Liczba populacji", title = hist_name[k]) + 
        theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
      index_hist <- index_hist + 1
    }
    
    df <- stack(as.data.frame(results[, c(1, 3, 5)])) 
    p_box <- ggplot(df, aes(x = ind, y = values)) +
      geom_boxplot(fill = "pink", color = "deeppink3") +
      stat_summary(fun = mean, geom = "point", shape = 4, size = 3, color = "deeppink3") +
      scale_x_discrete(labels = methods) +  
      labs(x = "Metoda", y = box_ylab[1], title = box_name[1]) +
      theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
    leng_plots[[index_plot]] <- arrangeGrob(p_hist[[1]], p_hist[[3]], p_hist[[5]], p_box, ncol = 2, top = title)
    
    df <- stack(as.data.frame(results[, c(2, 4, 6)])) 
    p_box <- ggplot(df, aes(x = ind, y = values)) +
      geom_boxplot(fill = "pink", color = "deeppink3") +
      stat_summary(fun = mean, geom = "point", shape = 4, size = 3, color = "deeppink3") +
      scale_x_discrete(labels = methods) +  
      labs(x = "Metoda", y = box_ylab[2], title = box_name[2]) +
      theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
    prob_plots[[index_plot]] <- arrangeGrob(p_hist[[2]], p_hist[[4]], p_hist[[6]], p_box, ncol = 2, top = title)
    index_plot <- index_plot + 1
  }
}
stopCluster(cl)


distribution = "not"

cl <- makeCluster(cores)
clusterExport(cl, c("bootstrap_sim", "one_sim"))
clusterSetRNGStream(cl, 67)
for (i in 1:length(N)) {
  for (j in 1:length(n_percent)) {
    p_hist <- list()
    index_hist <- 1
    title <- paste0("Rozkład wykładniczy")
    n <- round(n_percent[j] * N[i])
    results <- simulation(cl, N[i], n, alpha, distribution)
    write.csv2(results, file = file.path("wyniki/srednie", paste0("srednie_", N[i], "_", n_percent[j], "_exp.csv")), row.names = FALSE)
    
    for (k in 1:6) {
      df <- data.frame(values = results[, k])
      p_hist[[index_hist]] <- ggplot(df, aes(x = values)) +
        geom_histogram(bins = 30, fill = "paleturquoise2", color = "lightskyblue3") +
        labs(x = hist_xlab[k], y = "Liczba populacji", title = hist_name[k]) + 
        theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
      index_hist <- index_hist + 1
    }
    
    df <- stack(as.data.frame(results[, c(1, 3, 5)])) 
    p_box <- ggplot(df, aes(x = ind, y = values)) +
      geom_boxplot(fill = "paleturquoise2", color = "lightskyblue3") +
      stat_summary(fun = mean, geom = "point", shape = 4, size = 3, color = "lightskyblue3") +
      scale_x_discrete(labels = methods) +  
      labs(x = "Metoda", y = box_ylab[1], title = box_name[1]) +
      theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
    leng_plots[[index_plot]] <- arrangeGrob(p_hist[[1]], p_hist[[3]], p_hist[[5]], p_box, ncol = 2, top = title)
    
    df <- stack(as.data.frame(results[, c(2, 4, 6)])) 
    p_box <- ggplot(df, aes(x = ind, y = values)) +
      geom_boxplot(fill = "paleturquoise2", color = "lightskyblue3") +
      stat_summary(fun = mean, geom = "point", shape = 4, size = 3, color = "lightskyblue3") +
      scale_x_discrete(labels = methods) +  
      labs(x = "Metoda", y = box_ylab[2], title = box_name[2]) +
      theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
    prob_plots[[index_plot]] <- arrangeGrob(p_hist[[2]], p_hist[[4]], p_hist[[6]], p_box, ncol = 2, top = title)
    index_plot <- index_plot + 1
  }
}
stopCluster(cl)

index_plot_n <- 1
index_plot_e <- (index_plot - 1) / 2 + 1
for (i in 1:length(N)) {
  for (j in 1:length(n_percent)) {
    title <- paste0("Średnie długości przedziałów dla N = ", N[i], ", n/N = ", n_percent[j])
    ggsave(file.path("wyniki/srednie", paste0("dl_przedzial", N[i], "_", n_percent[j], ".png")),
           arrangeGrob(leng_plots[[index_plot_n]], leng_plots[[index_plot_e]], ncol = 2, top = title),
           width = 19, height = 8, bg = "white")
    title <- paste0("Średnie prawdopodobienstwa pokrycia przedziałów dla N = ", N[i], ", n/N = ", n_percent[j])
    ggsave(file.path("wyniki/srednie", paste0("pr_pokrycia", N[i], "_", n_percent[j], ".png")),
           arrangeGrob(prob_plots[[index_plot_n]], prob_plots[[index_plot_e]], ncol = 2, top = title),
           width = 19, height = 8, bg = "white")
    index_plot_n <- index_plot_n + 1
    index_plot_e <- index_plot_e + 1
  }
}