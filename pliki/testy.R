wilcoxon_test <- function(D)
{
  n <- length(D)
  W_plus <- sum(rank(abs(D)) * (D > 0))
  A <- abs(W_plus - n * (n+1) / 4)
  return(A)
}


wilcoxon_calibration <- function(N, n, M, alpha)
{
  candidates <- seq(0, n * (n+1) / 4 + 0.5, by = 0.5)
  
  sim_A <- replicate(M, { 
    Y <- rnorm(N, 0, 1)
    mu_N <- mean(Y)
    index <- sample.int(N, n, replace = FALSE)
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
    
    plot(results$delta, results$T.class_power, type = "b", col = "darkorchid4", pch = 16, ylim = c(0, 1), xlab = "delta", ylab = "Odsetek odrzuceń",
         main = paste0("Rozkład wykładniczy, N = ", N, ", n = ", n))
    points(results$delta, results$T.fpc_power, type = "b", pch = 16, col = "deeppink1")
    abline(h = alpha, lty = 2, col = "gray50")
    legend("top", legend = c("klasyczny t", "t z poprawką"),
           col = c("darkorchid4", "deeppink1"), pch = c(16, 16), lty = 1, bty = "n")
  } else
  {
    count_wxn <- numeric(length(delta))
    calibration <- wilcoxon_calibration(N, n, M = M_cal, alpha = alpha)
    cutoff <- calibration$cutoff
    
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
    
    plot(results$delta, results$T.class_power, type = "b", col = "darkorchid4", pch = 16, ylim = c(0, 1), xlab = "delta", ylab = "Odsetek odrzuceń",
         main = paste0("Rozkład standardowy normalny, N = ", N, ", n = ", n))
    points(results$delta, results$T.fpc_power, type = "b", pch = 16, col = "deeppink1")
    points(results$delta, results$W_power, type = "b", pch = 16, col = "darkslategray1")
    abline(h = alpha, lty = 2, col = "gray50")
    legend("top", legend = c("Klasyczny t", "t z poprawką", "Wilcoxon"),
           col = c("darkorchid4", "deeppink1", "darkslategray1"), pch = c(16, 16, 16), lty = 1, bty = "n")
  }
  
  attr(results, "distribution") <- distribution
  attr(results, "N") <- N
  attr(results, "n") <- n
  if (distribution != "exponential") {
    attr(results, "cutoff") <- calibration$cutoff
    attr(results, "level")  <- calibration$level
  }
  
  return(results)
}


set.seed(123)
delta <- c(-1, -0.5, 0, 0.5, 1)
m <- 50000
dir.create("wyniki/testy", showWarnings = FALSE, recursive = TRUE)

png("wyniki/testy/wykresy_normalny.png", width = 1400, height = 900, res = 120)
par(mfrow = c(2, 2), mar = c(4.2, 4.6, 2.5, 1))

results_normal_N_10 <- tests_sim(N=10, n = 8, delta = delta, m = m)
results_normal_N_80 <- tests_sim(N=80, n = 8, delta = delta, m = m)
results_normal_N_160 <- tests_sim(N=160, n = 8, delta = delta, m = m)
results_normal_N_1000 <- tests_sim(N=1000, n = 8, delta = delta, m = m)

dev.off()

png("wyniki/testy/wykresy_wykladniczy.png", width = 1400, height = 900, res = 120)
par(mfrow = c(2, 2), mar = c(4.2, 4.6, 2.5, 1))

results_exp_N_10 <- tests_sim(N=10, n = 8, delta = delta, m = m, distribution = "exponential")
results_exp_N_80 <- tests_sim(N=80, n = 8, delta = delta, m = m, distribution = "exponential")
results_exp_N_160 <- tests_sim(N=160, n = 8, delta = delta, m = m, distribution = "exponential")
results_exp_N_1000 <- tests_sim(N=1000, n = 8, delta = delta, m = m, distribution = "exponential")

dev.off()


library(gridExtra)
library(grid)


while (!is.null(dev.list())) dev.off()

make_table_panel <- function(df, title, cutoff = NULL, level = NULL) 
{
  df_format <- df
    
  for (col in setdiff(names(df_format), "delta")) 
  {
      df_format[[col]] <- sprintf("%.5f", df_format[[col]])
  }
    
  df_format$delta <- sprintf("%.1f", df_format$delta)
  col_labels <- c(delta = "delta",
                  T.class_power = "Klasyczny t",
                  T.fpc_power = "t z poprawką",
                  W_power = "Wilcoxon")
  colnames(df_format) <- unname(col_labels[colnames(df_format)])
    
  tbl <- tableGrob(df_format, rows = NULL, theme = ttheme_default(base_size = 10))
    
  if (!is.null(cutoff) && !is.null(level)) 
  {
    subtitle <- sprintf("Wilcoxon: próg odcięcia (cutoff) = %g, poziom z kalibracji = %.5f", cutoff, level)
    arrangeGrob(textGrob(title, gp = gpar(fontsize = 11, fontface = "bold")),
                textGrob(subtitle, gp = gpar(fontsize = 9,  col = "gray30")),
                tbl,
                ncol = 1,
                heights = unit(c(0.7, 0.5, 4.8), "cm"))
  } else 
  {
    arrangeGrob(textGrob(title, gp = gpar(fontsize = 11, fontface = "bold")),
                          tbl,
                          ncol = 1,
                          heights = unit(c(0.7, 4.8), "cm"))
  }
}

cairo_pdf("wyniki/testy/tabelki_wynikow.pdf", width = 11.7, height = 8.3, onefile = TRUE)

tryCatch(
{
  grid.arrange(make_table_panel(results_normal_N_10, "Rozkład standardowy normalny | N = 10, n = 8",
                                cutoff = attr(results_normal_N_10, "cutoff"),
                                level  = attr(results_normal_N_10, "level")),
               make_table_panel(results_normal_N_80, "Rozkład standardowy normalny | N = 80, n = 8",
                                cutoff = attr(results_normal_N_80, "cutoff"),
                                level  = attr(results_normal_N_80, "level")),
               make_table_panel(results_normal_N_160, "Rozkład standardowy normalny | N = 160, n = 8",
                                cutoff = attr(results_normal_N_160, "cutoff"),
                                level  = attr(results_normal_N_160, "level")),
               make_table_panel(results_normal_N_1000, "Rozkład standardowy normalny | N = 1000, n = 8",
                                cutoff = attr(results_normal_N_1000, "cutoff"),
                                level  = attr(results_normal_N_1000, "level")),
               ncol = 2,
               top = textGrob("Wyniki symulacji — rozkład standardowy normalny (m = 50 000)",
                                 gp = gpar(fontsize = 14, fontface = "bold")))
  grid.arrange(make_table_panel(results_exp_N_10, "Rozkład wykładniczy | N = 10, n = 8"),
               make_table_panel(results_exp_N_80, "Rozkład wykładniczy | N = 80, n = 8"),
               make_table_panel(results_exp_N_160, "Rozkład wykładniczy | N = 160, n = 8"),
               make_table_panel(results_exp_N_1000, "Rozkład wykładniczy | N = 1000, n = 8"),
               ncol = 2,
               top = textGrob("Wyniki symulacji — przesunięty rozkład wykładniczy (m = 50 000)",
                                 gp = gpar(fontsize = 14, fontface = "bold")))
}, finally = dev.off())

#file.size("wyniki/testy/tabelki_wynikow.pdf")