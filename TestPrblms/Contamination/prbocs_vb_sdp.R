# Function for PRBOCS-VB-SDP
prbocs_vb_sdp <- function(data, evalBudget, n_iter, n_vars, xTrain, xTrain_in, order){
  lambda <- 0.2
  
  vb_sdp_result <- matrix(0, evalBudget, n_vars)
  vb_sdp_data <- data[, -1]
  
  duplicate_cols <- which(duplicated(as.list(vb_sdp_data)))
  data_reduced <- vb_sdp_data[, !duplicated(as.list(vb_sdp_data))]
  
  X <- as.matrix(data_reduced)
  Y <- data[, 1]
  
  vb_model <- svb.fit(
    X = X,
    Y = Y,
    family = "linear",
    slab = "laplace",
    intercept = TRUE
  )
  
  for (t in 1:n_iter) {
    cat("prbocs_vb_sdp_iteration_", t, "\n")
    
    # Map VB mean coefficients back to full feature dimension
    full_mu <- numeric(ncol(vb_sdp_data))
    kept_cols <- setdiff(seq_along(full_mu), duplicate_cols)
    full_mu[kept_cols] <- vb_model$mu
    
    for (col in duplicate_cols) {
      dup_column <- vb_sdp_data[, col]
      original_col <- which(apply(vb_sdp_data, 2, function(x) all(x == dup_column)) & 
                              !(seq_along(vb_sdp_data) %in% duplicate_cols))
      if (length(original_col) == 1) {
        full_mu[col] <- full_mu[original_col]
      }
    }
    
    # Assemble full coefficient vector with names matching data columns
    coeffs <- c(vb_model$intercept, full_mu)
    names(coeffs) <- c("(Intercept)", colnames(vb_sdp_data))
    
    # Solve acquisition via SDP Relaxation
    sdp_res <- sdp_relaxation(coeffs, n_vars, lambda, removed_columns = character(0))
    x_new <- sdp_res$model
    
    x_new <- matrix(x_new, nrow = 1, ncol = n_vars)
    
    # Evaluate objective function
    y_new <- model(x_new, seed)
    x_new_in_comb <- order_effects(x_new, order)
    x_new_in <- x_new_in_comb$xTrain_in
    
    data_new <- data.frame(y = y_new, x_new_in)
    data <- rbind(data, data_new)
    vb_sdp_result[t, ] <- x_new
    
    # Refit Variational Bayes model
    vb_sdp_data <- data[, -1]
    duplicate_cols <- which(duplicated(as.list(vb_sdp_data)))
    data_reduced <- vb_sdp_data[, !duplicated(as.list(vb_sdp_data))]
    
    X <- as.matrix(data_reduced)
    Y <- data[, 1]
    
    vb_model <- svb.fit(
      X = X,
      Y = Y,
      family = "linear",
      slab = "laplace",
      intercept = TRUE
    )
  }
  
  return(list(solution = tail(vb_sdp_data, n = 1), data = data, model = vb_model))
}