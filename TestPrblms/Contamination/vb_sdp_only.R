source("~/sonic/sample_models.R")
source("~/sonic/Contamination.R")
source("~/sonic/ordertheta_interaction.R")
source("~/sonic/semi_def_progm_vb.R")
source("~/sonic/prbocs_vb_sdp.R") # Load new function

library(sparsevb)
library(lpSolve)
library(ompr)
library(ompr.roi)
library(ROI)

# Define simulation constants matching previous runs
n_vars <- 25
evalBudget <- 250
n_init <- 10
order <- 2
seed <- 1

# ---------------------------------------------------------
# DEFINE TRUE MODEL
# ---------------------------------------------------------
model <- function(x_vals, seed){
  contamination_prob(x_vals, 100, seed) 
}


folder_name <- paste0("sdp_n_vars=", n_vars)

args <- commandArgs(trailingOnly = TRUE)
instance_id <- if(length(args) > 0) as.integer(args[1]) else 1

cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "- Running VB-SDP for instance", instance_id, "\n")

# Recreate initial training samples deterministically using identical seed logic
inst_seed <- seed + instance_id
set.seed(inst_seed)

x_vals <- sample_models(n_init, n_vars)
y_vals <- contamination_prob(x_vals, 100, seed)

n_iter <- evalBudget - nrow(x_vals)
xTrain_in_comb <- order_effects(x_vals, order)
X <- xTrain_in_comb$xTrain_in
data <- data.frame(y = y_vals, X)

# Run only PRBOCS-VB-SDP
start_time <- Sys.time()
prbocs_vb_sdp_res <- prbocs_vb_sdp(data, evalBudget, n_iter, n_vars, x_vals, X, order)
elapsed_time <- Sys.time() - start_time

vb_sdp_output <- list(
  instance_id = instance_id, 
  prbocs_vb_sdp_result = prbocs_vb_sdp_res, 
  time_taken = elapsed_time
)

# Load existing RData instance, attach new output, and overwrite/save
file_path <- file.path(folder_name, paste0("instance_", instance_id, ".RData"))
if (file.exists(file_path)) {
  res <- readRDS(file_path)
  res$PRBOCS_VB_SDP <- vb_sdp_output
  saveRDS(res, file = file_path)
} else {
  saveRDS(list(PRBOCS_VB_SDP = vb_sdp_output), file = file_path)
}

cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "- Done instance", instance_id, "\n")
