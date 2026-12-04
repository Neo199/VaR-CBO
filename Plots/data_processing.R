#Data structure
#i <- instance_id
#vd[[i]] gives the instance and within it all the methods
#and their respective datasets and models

library(xtable)
library(ggplot2)
library(dplyr)
library(patchwork)

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
instance_ids <- setdiff(1:20, 11)    # 20 instances, instance 11 is missing (19 used)

old_dir <- "/Users/niyati/Projects:Codes/VaR-CBO/TestPrblms/Contamination/n_vars=25"
new_dir <- "/Users/niyati/Projects:Codes/VaR-CBO/TestPrblms/Contamination/sdp_n_vars=25"
out_dir <- new_dir

# Number of iterations to plot. Every method is cut to its first n_iter rows,
# so SDP (250 rows) is compared with the others (200 rows) on equal footing.
# Set to NULL to use the shortest method's length automatically.
n_iter <- 200

# Plot order / labels  (names = element names in the files, values = labels on plots)
method_labels <- c(
  BOCS_SA       = "BOCS-SA",
  BOCS_SDP      = "BOCS-SDP",
  BOCS_GA       = "BOCS-GA",
  PRBOCS        = "PRCBO-BFGS",
  PRBOCS_GA     = "PRCBO-GA",
  PRBOCS_VB     = "VaR-CBO-BFGS",
  PRBOCS_VB_GA  = "VaR-CBO-GA",
  PRBOCS_VB_SDP = "VaR-CBO-SDP"       # comes from the new folder
)
new_methods <- c("PRBOCS_VB_SDP")      # methods loaded from new_dir

# One colour per method (8 colours, stable across all plots)
cb_palette <- setNames(
  c("#1B9E77", "#D95F02", "#7570B3", "#E7298A",
   "#56B4E9", "#F0E442", "#0072B2", "#CC79A7"),
  unname(method_labels)
)

# ---------------------------------------------------------------
# Load instances
# ---------------------------------------------------------------
load_dir <- function(dir, tag) {
  if (!dir.exists(dir)) stop("[", tag, "] folder not found: ", dir)
  out <- list()
  for (i in instance_ids) {
    f <- file.path(dir, paste0("instance_", i, ".RData"))
    if (file.exists(f)) out[[as.character(i)]] <- readRDS(f)
    else message("[", tag, "] missing instance ", i)
  }
  out
}
vd_old <- load_dir(old_dir, "old")
vd_new <- load_dir(new_dir, "new")

# Only use instances present in both folders
ids <- intersect(names(vd_old), names(vd_new))
message("Instances used (", length(ids), "): ", paste(ids, collapse = ", "))

# ---------------------------------------------------------------
# Extract data / time for each method, same as original:
#   vd[[i]]$METHOD$<something>_result$data   and   vd[[i]]$METHOD$time_taken
# The "<something>_result" name is detected automatically.
# ---------------------------------------------------------------
get_data <- function(vd, i, elem) {
  e <- vd[[i]][[elem]]
  if (is.null(e)) return(NULL)
  for (rn in grep("result", names(e), value = TRUE)) {
    d <- e[[rn]]$data
    if (is.data.frame(d) && "y" %in% names(d)) return(d)
  }
  NULL
}
get_time <- function(vd, i, elem) vd[[i]][[elem]]$time_taken

summary_list <- list()
time_list <- list()
for (elem in names(method_labels)) {
  vd <- if (elem %in% new_methods) vd_new else vd_old
  lab <- method_labels[[elem]]
  summary_list[[lab]] <- lapply(ids, function(i) get_data(vd, i, elem))
  time_list[[lab]]    <- lapply(ids, function(i) get_time(vd, i, elem))
  n_ok <- sum(!sapply(summary_list[[lab]], is.null))
  rows <- sapply(summary_list[[lab]], function(d) if (is.null(d)) NA else nrow(d))
  message(sprintf("%-14s (%s): %d/%d instances, rows per instance: %s",
                  lab, elem, n_ok, length(ids),
                  paste(unique(rows[!is.na(rows)]), collapse = "/")))
}
# Drop methods with no data at all
summary_list <- Filter(function(l) any(!sapply(l, is.null)), summary_list)

# Cut every method to the same number of iterations
if (is.null(n_iter)) {
  n_iter <- min(unlist(lapply(summary_list, function(l)
    sapply(Filter(Negate(is.null), l), nrow))))
}
summary_list <- lapply(summary_list, function(l)
  lapply(l, function(d) if (is.null(d)) NULL else d[seq_len(min(n_iter, nrow(d))), , drop = FALSE]))
message("All methods truncated to ", n_iter, " iterations")

# ---------------------------------------------------------------
# Rowwise mean & CI
#   running_best = TRUE  -> cummin applied per instance first
# ---------------------------------------------------------------
get_mean_df <- function(method_list, method_name, running_best = FALSE) {
  valid_list <- Filter(function(x) {
    !is.null(x) && is.data.frame(x) && "y" %in% names(x)
  }, method_list)
  if (length(valid_list) == 0) return(NULL)
  
  num_rows <- min(sapply(valid_list, nrow))
  M <- do.call(cbind, lapply(valid_list, function(df) {
    y <- df$y[1:num_rows]
    if (running_best) cummin(y) else y
  }))                                   # num_rows x n_instances matrix
  
  n <- ncol(M)
  y_means <- rowMeans(M)
  stderr <- apply(M, 1, sd) / sqrt(n)
  error_margin <- qt(0.975, df = n - 1) * stderr
  
  data.frame(
    row = 1:num_rows,
    mean_y = y_means,
    ci_lower = y_means - error_margin,
    ci_upper = y_means + error_margin,
    method = method_name
  )
}

# --- Combined summary dataframe ---
all_results <- do.call(rbind, lapply(names(summary_list), function(name)
  get_mean_df(summary_list[[name]], name)))
all_results$method <- factor(all_results$method, levels = names(summary_list))

# === Plot 1: Mean Objective Value Across Methods ===
mean_plot <- ggplot(all_results, aes(x = row, y = mean_y, color = method)) +
  geom_line(linewidth = 0.7, alpha = 0.9, lineend = "round") +
  scale_color_manual(values = cb_palette) +
  labs(x = "Iteration", y = "Mean Objective Value") +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 11),
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.text = element_text(size = 12),
        panel.grid.minor = element_blank())

# === Plot 2: Best Objective Value Across Methods (minimising) ===
best_results <- all_results %>%
  group_by(method) %>%
  arrange(row) %>%
  mutate(best_y = cummin(mean_y))

best_plot <- ggplot(best_results, aes(x = row, y = best_y, color = method)) +
  geom_line(linewidth = 0.7, alpha = 0.9, lineend = "round") +
  scale_color_manual(values = cb_palette) +
  labs(x = "Iteration", y = "Best Objective Value") +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 11),
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.text = element_text(size = 12),
        panel.grid.minor = element_blank())

# === Save as PDFs ===
ggsave(file.path(out_dir, "mean_objective_methods_sdp.pdf"), mean_plot,
       device = cairo_pdf, width = 11, height = 6, units = "in", bg = "white")
ggsave(file.path(out_dir, "best_objective_contamination25_sdp.pdf"), best_plot,
       device = cairo_pdf, width = 11, height = 6, units = "in", bg = "white")

# --- Summary table ---
summary_table <- all_results %>%
  group_by(method) %>%
  summarise(Mean = mean(mean_y), SD = sd(mean_y),
            Best = min(mean_y), Worst = max(mean_y)) %>%
  mutate(across(where(is.numeric), ~ round(., 2)))

xt <- xtable(summary_table,
             caption = "Summary of objective values across optimization methods.",
             label = "tab:summary_methods",
             align = c("l", "l", "r", "r", "r", "r"))
print(xt, include.rownames = FALSE, sanitize.text.function = identity,
      comment = FALSE, booktabs = TRUE, caption.placement = "top")

# --- Grid of CI plots (one per method), running best per instance ---
methods <- names(summary_list)
ci_plots <- lapply(methods, function(method_name) {
  df <- get_mean_df(summary_list[[method_name]], method_name, running_best = TRUE)
  col <- cb_palette[[method_name]]
  ggplot(df, aes(x = row, y = mean_y)) +
    geom_line(color = col, linewidth = 0.6) +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), fill = col, alpha = 0.2) +
    labs(title = method_name, x = "Iteration", y = "Best Objective Value") +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 8),
          axis.text = element_text(size = 7),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.2, colour = "grey85"))
})
ci_grid_plot <- wrap_plots(ci_plots, ncol = 2)

ggsave(file.path(out_dir, "cummin_ci_plots_grid_ins19_contamination25_2cols_sdp.pdf"),
       ci_grid_plot, device = cairo_pdf, width = 8, height = 10,
       units = "in", bg = "white")

#-----------------------------
# Computational efficiency
#-----------------------------
time_to_hours   <- function(x) as.numeric(x, units = "hours")
time_to_minutes <- function(x) as.numeric(x, units = "mins")

time_list <- time_list[names(summary_list)]

time_df <- do.call(rbind, lapply(names(time_list), function(name) {
  times <- sapply(Filter(Negate(is.null), time_list[[name]]), time_to_hours)
  data.frame(Method = name, Time = sprintf("%.2f", mean(times)), check.names = FALSE)
}))
print(xtable(time_df,
             caption = "Computation Time (in hours) for Each Method",
             label = "tab:time_results"),
      include.rownames = FALSE, sanitize.text.function = identity)

boxplot_data <- do.call(rbind, lapply(names(time_list), function(name) {
  times <- sapply(Filter(Negate(is.null), time_list[[name]]), time_to_minutes)
  data.frame(Method = name, Time_minutes = times)
}))
boxplot_data$Method <- factor(boxplot_data$Method, levels = names(summary_list))

p1 <- ggplot(boxplot_data, aes(x = Method, y = Time_minutes, fill = Method)) +
  geom_boxplot(outlier.shape = 1, outlier.size = 2, outlier.alpha = 0.7) +
  theme_minimal(base_size = 14) +
  labs(title = "Execution Time Comparison (Log Scale)",
       x = "Method", y = "Time (minutes, log scale)") +
  theme(legend.position = "none",
        plot.title = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 12)) +
  scale_fill_manual(values = cb_palette) +
  scale_y_log10() +
  annotation_logticks(sides = "l")

ggsave(file.path(out_dir, "time_box_contamination25_sdp.pdf"), p1,
       device = cairo_pdf, width = 9, height = 6, units = "in", bg = "white")

time_summary <- boxplot_data %>%
  group_by(Method) %>%
  summarize(Mean = mean(Time_minutes), SD = sd(Time_minutes),
            Median = median(Time_minutes), Min = min(Time_minutes),
            Max = max(Time_minutes),
            Q1 = quantile(Time_minutes, 0.25), Q3 = quantile(Time_minutes, 0.75))
print(time_summary)
