################################################################################
# Misclustering simulations: baseline comparisons, varying both parameters,
# varying r3, and varying d_cov.
#
# All shaded regions show mean +/- 1 Monte Carlo standard deviation across
# nsim replicates. They are SD bands.
################################################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(future)
  library(future.apply)
})

# Load the simulation/model functions.
# Change this path if the helper file is stored elsewhere on your computer.
source("D:/HET_COV_SBM_CODE/SIMULATIONS/Helper functions for alpha0.R")

# Main settings ---------------------------------------------------------------
nsim <- 100                 # no of monte carlo replications
set.seed(1234)
r_value <- 0.01 # r1=r2=r=0.01
K_value <- 3  # K = no of communities
T_value <- 2  # T = no of types/modes
R_value <- 3  # R =cov dimension

# Windows-safe parallel setup. Use at least one worker.
workers <- max(1L, as.integer(future::availableCores()) - 1L)
future::plan(future::multisession, workers = workers)

# Common helper functions -----------------------------------------------------
get_stats <- function(mat, denominator = 1) {
  data.frame(
    mean = rowMeans(mat, na.rm = TRUE) / denominator,
    sd   = apply(mat, 1, sd, na.rm = TRUE) / denominator
  )
}

# Baseline-method labels and colours. These match the initial comparisons.
method_order <- c("hetcov", "het", "homcov", "hom")
method_labels <- c(
  hetcov = "Multi-Cov-SC",
  het    = "Multi-SC",
  homcov = "Uni-Cov-SC",
  hom    = "Uni-SC"
)
method_colours <- c(
  hetcov = "firebrick1",
  het    = "royalblue",
  homcov = "forestgreen",
  hom    = "black"
)

make_baseline_df <- function(count_mats, x_values, denominator) {
  rows <- list()
  row_id <- 1L
  
  for (mode in 1:2) {
    for (method in method_order) {
      mat_name <- paste0(method, mode)
      stat <- get_stats(count_mats[[mat_name]], denominator)
      
      rows[[row_id]] <- data.frame(
        x = x_values,
        mean = stat$mean,
        sd = stat$sd,
        method = method,
        panel = paste0("Mode ", mode)
      )
      row_id <- row_id + 1L
    }
  }
  
  out <- bind_rows(rows)
  out$method <- factor(out$method, levels = method_order)
  out$panel <- factor(out$panel, levels = c("Mode 1", "Mode 2"))
  out
}

plot_baseline <- function(df, x_label) {
  ggplot(df, aes(x = x, y = mean, colour = method, fill = method)) +
    geom_ribbon(
      aes(
        ymin = pmax(0, mean - sd),
        ymax = pmin(1, mean + sd)
      ),
      alpha = 0.20,
      colour = NA
    ) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~panel, nrow = 1) +
    scale_colour_manual(
      values = method_colours,
      breaks = method_order,
      labels = method_labels,
      name = "Method"
    ) +
    scale_fill_manual(values = method_colours, guide = "none") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = x_label, y = "Misclustering Error Rate") +
    theme_minimal() +
    theme(
      axis.title.y = element_text(size = 8),
      legend.position = "none"
    )
}

# Run one of the baseline comparisons. Each method is called ONCE per
# replicate, and both modes' misclustering counts are taken from that single
# network, so Mode 1 and Mode 2 are evaluated on the same simulated network.
run_baseline_comparison <- function(x_values,
                                    varying = c("r3", "d"),
                                    fixed_d = 0.5,
                                    fixed_r3 = 0.2,
                                    n = 250) {
  varying <- match.arg(varying)
  
  mat_names <- c(
    "hetcov1", "hetcov2", "het1", "het2",
    "homcov1", "homcov2", "hom1", "hom2"
  )
  count_mats <- setNames(
    lapply(mat_names, function(z) {
      matrix(NA_real_, nrow = length(x_values), ncol = nsim)
    }),
    mat_names
  )
  
  for (i in seq_along(x_values)) {
    if (varying == "r3") {
      d_current <- fixed_d
      r3_current <- x_values[i]
    } else {
      d_current <- x_values[i]
      r3_current <- fixed_r3
    }
    
    message(
      "Baseline varying ", varying, ": ",
      i, "/", length(x_values), " (value = ", x_values[i], ")"
    )
    
    res <- future.apply::future_lapply(
      seq_len(nsim),
      function(sim) {
        list(
          hetcov = het_cov_sbm(
            d = d_current, r = r_value, r3 = r3_current,
            n = n, K = K_value, T = T_value, R = R_value
          ),
          het = heterogeneous_sbm(
            r = r_value, r3 = r3_current,
            n = n, K = K_value, T = T_value
          ),
          homcov = homogeneous_cov_sbm(
            d = d_current, r = r_value,
            n = n, K = K_value, T = T_value, R = R_value
          ),
          hom = homogeneous_sbm(
            r = r_value, n = n, K = K_value
          )
        )
      },
      future.seed = TRUE
    )
    
    for (mat_name in mat_names) {
      mode_index <- if (grepl("1$", mat_name)) 1L else 2L
      method_name <- sub("[12]$", "", mat_name)   # hetcov, het, homcov, hom
      count_mats[[mat_name]][i, ] <- vapply(
        res,
        function(z) z[[method_name]][[mode_index]],
        numeric(1)
      )
    }
  }
  
  list(
    count_mats = count_mats,
    data = make_baseline_df(count_mats, x_values, denominator = n / 2)
  )
}

################################################################################
# 1. BASELINE COMPARISON: VARY r3, FIX d_cov = 0.5 (n = 250)
################################################################################

r3_vals_baseline <- seq(0, 0.7, by = 0.05)

baseline_r3 <- run_baseline_comparison(
  x_values = r3_vals_baseline,
  varying = "r3",
  fixed_d = 0.5,
  n = 250
)

p_baseline_r3 <- plot_baseline(
  baseline_r3$data,
  x_label = expression(r[3])
)
print(p_baseline_r3)

################################################################################
# 2. BASELINE COMPARISON: VARY d_cov, FIX r3 = 0.2 (n = 250)
################################################################################

d_vals_baseline <- seq(0, 0.94, by = 0.05)

baseline_d <- run_baseline_comparison(
  x_values = d_vals_baseline,
  varying = "d",
  fixed_r3 = 0.2,
  n = 250
)

p_baseline_d <- plot_baseline(
  baseline_d$data,
  x_label = expression(d[cov])
)
print(p_baseline_d)

################################################################################
# 3. VARY BOTH (d_cov, r3): DIAGONAL PAIRS, n = 250 AND n = 500
################################################################################

r3_both_vals <- seq(0, 0.75, by = 0.05)
d_both_vals  <- seq(0, 0.75, by = 0.05)
stopifnot(length(r3_both_vals) == length(d_both_vals))

# Each point is the pair (d_cov, r3); the x-axis labels are shown as (r3,d_cov).
both_pairs <- Map(
  function(d, r3) c(d = d, r3 = r3),
  d_both_vals,
  r3_both_vals
)
both_x_labels <- vapply(
  both_pairs,
  function(z) sprintf("(%.2f, %.2f)", z["r3"], z["d"]),
  character(1)
)
both_x_index <- seq_along(both_pairs)

n_values_both <- c(250, 500)
both_mats <- list()
for (nn in n_values_both) {
  for (mode in 1:2) {
    both_mats[[paste0("n", nn, "_mode", mode)]] <- matrix(
      NA_real_, nrow = length(both_pairs), ncol = nsim
    )
  }
}

for (i in seq_along(both_pairs)) {
  d_current <- both_pairs[[i]]["d"]
  r3_current <- both_pairs[[i]]["r3"]
  
  message(
    "Vary both: ", i, "/", length(both_pairs),
    " (r3 = ", r3_current, ", d_cov = ", d_current, ")"
  )
  
  res <- future.apply::future_lapply(
    seq_len(nsim),
    function(sim) {
      list(
        n250 = het_cov_sbm(
          d = d_current, r = r_value, r3 = r3_current,
          n = 250, K = K_value, T = T_value, R = R_value
        ),
        n500 = het_cov_sbm(
          d = d_current, r = r_value, r3 = r3_current,
          n = 500, K = K_value, T = T_value, R = R_value
        )
      )
    },
    future.seed = TRUE
  )
  
  for (nn in n_values_both) {
    result_name <- paste0("n", nn)
    for (mode in 1:2) {
      both_mats[[paste0("n", nn, "_mode", mode)]][i, ] <- vapply(
        res,
        function(z) z[[result_name]][[mode]],
        numeric(1)
      ) / (nn / 2)
    }
  }
}

# Convert replicate-level rates to mean and SD for plotting.
both_rows <- list()
row_id <- 1L
for (nn in n_values_both) {
  for (mode in 1:2) {
    stat <- get_stats(
      both_mats[[paste0("n", nn, "_mode", mode)]],
      denominator = 1
    )
    both_rows[[row_id]] <- data.frame(
      x_index = both_x_index,
      mean = stat$mean,
      sd = stat$sd,
      sample_size = paste0("n = ", nn),
      mode = paste0("Mode ", mode)
    )
    row_id <- row_id + 1L
  }
}

both_df <- bind_rows(both_rows)
both_df$sample_size <- factor(
  both_df$sample_size,
  levels = c("n = 250", "n = 500")
)
both_df$mode <- factor(both_df$mode, levels = c("Mode 1", "Mode 2"))

p_vary_both <- ggplot(
  both_df,
  aes(x = x_index, y = mean, colour = sample_size, fill = sample_size)
) +
  geom_ribbon(
    aes(
      ymin = pmax(0, mean - sd),
      ymax = pmin(1, mean + sd)
    ),
    alpha = 0.20,
    colour = NA
  ) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~mode, nrow = 1) +
  scale_colour_manual(
    values = c("n = 250" = "black", "n = 500" = "red"),
    name = "Sample size"
  ) +
  scale_fill_manual(
    values = c("n = 250" = "black", "n = 500" = "red"),
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = both_x_index,
    labels = both_x_labels,
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = expression(paste("(", r[3], ", ", d[cov], ")")),
    y = "Average Misclustering Error Rate"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
    axis.title = element_text(size = 9),
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

print(p_vary_both)

################################################################################
# 4. HELPER FUNCTIONS FOR VARYING ONE PARAMETER WITH TWO FIXED CURVES
################################################################################

# This function is used for both:
#   (a) varying r3 with d_cov fixed at 0.3 and 0.5;
#   (b) varying d_cov with r3 fixed at 0.1 and 0.3.
# The matrices store replicate-level misclustering ERROR RATES, so the SD
# ribbons are computed across the nsim rates at each x value.
simulate_fixed_parameter_curves <- function(x_values,
                                            fixed_values,
                                            varying_param = c("r3", "d"),
                                            n_values = c(250, 500)) {
  varying_param <- match.arg(varying_param)
  out <- list()
  
  for (nn in n_values) {
    for (fixed_value in fixed_values) {
      result_key <- paste0(
        "n", nn, "_fixed_", sprintf("%.2f", fixed_value)
      )
      out[[result_key]] <- list(
        mode1 = matrix(NA_real_, nrow = length(x_values), ncol = nsim),
        mode2 = matrix(NA_real_, nrow = length(x_values), ncol = nsim)
      )
      
      for (i in seq_along(x_values)) {
        if (varying_param == "r3") {
          d_current <- fixed_value
          r3_current <- x_values[i]
        } else {
          d_current <- x_values[i]
          r3_current <- fixed_value
        }
        
        message(
          "Varying ", varying_param,
          " | n = ", nn,
          " | fixed value = ", fixed_value,
          " | x = ", x_values[i],
          " | point ", i, "/", length(x_values)
        )
        
        res <- future.apply::future_lapply(
          seq_len(nsim),
          function(sim) {
            het_cov_sbm(
              d = d_current, r = r_value, r3 = r3_current,
              n = nn, K = K_value, T = T_value, R = R_value
            )
          },
          future.seed = TRUE
        )
        
        out[[result_key]]$mode1[i, ] <- vapply(
          res, function(z) z[[1]], numeric(1)
        ) / (nn / 2)
        out[[result_key]]$mode2[i, ] <- vapply(
          res, function(z) z[[2]], numeric(1)
        ) / (nn / 2)
      }
    }
  }
  
  out
}

make_fixed_parameter_df <- function(results,
                                    x_values,
                                    fixed_values,
                                    n_values,
                                    fixed_param_label) {
  rows <- list()
  row_id <- 1L
  
  for (nn in n_values) {
    for (fixed_value in fixed_values) {
      result_key <- paste0(
        "n", nn, "_fixed_", sprintf("%.2f", fixed_value)
      )
      
      for (mode in 1:2) {
        stat <- get_stats(
          results[[result_key]][[paste0("mode", mode)]],
          denominator = 1
        )
        
        rows[[row_id]] <- data.frame(
          x = x_values,
          mean = stat$mean,
          sd = stat$sd,
          sample_size = paste0("n = ", nn),
          curve = paste0(
            fixed_param_label, " = ",
            format(fixed_value, trim = TRUE, nsmall = 1)
          ),
          mode = paste0("Mode ", mode)
        )
        row_id <- row_id + 1L
      }
    }
  }
  
  out <- bind_rows(rows)
  out$mode <- factor(out$mode, levels = c("Mode 1", "Mode 2"))
  out$sample_size <- factor(
    out$sample_size,
    levels = paste0("n = ", n_values)
  )
  curve_levels <- unique(out$curve)
  out$curve <- factor(out$curve, levels = curve_levels)
  out
}

plot_fixed_parameter_curves <- function(df,
                                        n_to_plot,
                                        x_label,
                                        legend_title) {
  df_n <- df %>% filter(sample_size == paste0("n = ", n_to_plot))
  curve_levels <- levels(droplevels(df_n$curve))
  curve_colours <- setNames(c("black", "red")[seq_along(curve_levels)],
                            curve_levels)
  
  ggplot(df_n, aes(x = x, y = mean, colour = curve, fill = curve)) +
    geom_ribbon(
      aes(
        ymin = pmax(0, mean - sd),
        ymax = pmin(1, mean + sd)
      ),
      alpha = 0.20,
      colour = NA
    ) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~mode, nrow = 1) +
    scale_colour_manual(values = curve_colours, name = legend_title) +
    scale_fill_manual(values = curve_colours, guide = "none") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = x_label, y = "Average Misclustering Error Rate") +
    theme_minimal() +
    theme(
      axis.title = element_text(size = 9),
      legend.position = "top",
      panel.grid.minor = element_blank()
    )
}

################################################################################
# 5. VARY r3, FIX d_cov = 0.3 AND 0.5; n = 250 AND n = 500
################################################################################

r3_vals_fixed_d <- seq(0, 0.7, by = 0.05)
d_fixed_vals <- c(0.3, 0.5)
n_values_fixed_curves <- c(250, 500)

vary_r3_results <- simulate_fixed_parameter_curves(
  x_values = r3_vals_fixed_d,
  fixed_values = d_fixed_vals,
  varying_param = "r3",
  n_values = n_values_fixed_curves
)

vary_r3_df <- make_fixed_parameter_df(
  results = vary_r3_results,
  x_values = r3_vals_fixed_d,
  fixed_values = d_fixed_vals,
  n_values = n_values_fixed_curves,
  fixed_param_label = "d_cov"
)

p_vary_r3_n250 <- plot_fixed_parameter_curves(
  vary_r3_df,
  n_to_plot = 250,
  x_label = expression(r[3]),
  legend_title = expression(d[cov])
)

p_vary_r3_n500 <- plot_fixed_parameter_curves(
  vary_r3_df,
  n_to_plot = 500,
  x_label = expression(r[3]),
  legend_title = expression(d[cov])
)

print(p_vary_r3_n250)
print(p_vary_r3_n500)

################################################################################
# 6. VARY d_cov, FIX r3 = 0.1 AND 0.3; n = 250 AND n = 500
################################################################################

d_vals_fixed_r3 <- seq(0, 0.8, by = 0.05)
r3_fixed_vals <- c(0.1, 0.3)

vary_d_results <- simulate_fixed_parameter_curves(
  x_values = d_vals_fixed_r3,
  fixed_values = r3_fixed_vals,
  varying_param = "d",
  n_values = n_values_fixed_curves
)

vary_d_df <- make_fixed_parameter_df(
  results = vary_d_results,
  x_values = d_vals_fixed_r3,
  fixed_values = r3_fixed_vals,
  n_values = n_values_fixed_curves,
  fixed_param_label = "r3"
)

p_vary_d_n250 <- plot_fixed_parameter_curves(
  vary_d_df,
  n_to_plot = 250,
  x_label = expression(d[cov]),
  legend_title = expression(r[3])
)

p_vary_d_n500 <- plot_fixed_parameter_curves(
  vary_d_df,
  n_to_plot = 500,
  x_label = expression(d[cov]),
  legend_title = expression(r[3])
)

print(p_vary_d_n250)
print(p_vary_d_n500)

################################################################################
# Restore the default sequential plan when all simulations are complete.
################################################################################

future::plan(future::sequential)

message("All simulations and plots completed. nsim = ", nsim)