semi_estimation <- function(y_vec, X_target, Y_train, Delta_train, X_train,
                            max_iter = 2000, learning.rate = 0.5, kappa=0.5,
                            stop_value = 0.001) {
  n <- length(Y_train)
  K <- nrow(X_target)
  m <- length(y_vec)
  h <- n^(-1/5)
  # Step 1: estimate G(t)
  km_fit_G <- survfit(Surv(Y_train, 1 - Delta_train) ~ 1)
  km_summary <- summary(km_fit_G, times = Y_train, extend = TRUE)
  G <- km_summary$surv


  G[G < 0.01] <- 0.01

  # Step 2: compute weight
  boosting_beta <- function(y, delta, X, max_iter = 2000, learning.rate = 0.5,
                            kappa=0.5, stop_value = 0.001) {
    n <- length(y)
    p <- ncol(X)
    beta <- rep(0, p)
    y = log(y)
    # Kaplana¢Ga!¡±Meier a?¢FX G(y) = P(C > y)i??ao?a??e!L-c?o (1 - delta)
    fit_G <- survfit(survival::Surv(y, 1 - delta) ~ 1)
    G_fun <- stepfun(fit_G$time, c(1, fit_G$surv))
    G_y <- G_fun(y)
    G_y[G_y <= 1e-8] <- 1e-8
    w <- delta / G_y  # ICPW a??e??
    loss <- function(beta) {
      r <- as.vector(y - X %*% beta)
      sum(w * r^2)/n
    }

    loss_vec <- numeric(max_iter)
    for (iter in 1:max_iter) {
      r <- as.vector(y - X %*% beta)
      grad <- as.vector(-2 * t(X) %*% (w * r) / n)
      j <- which.max(abs(grad))
      xj <- X[, j]
      num <- sum(w * r * xj)
      den <- sum(w * xj^2)
      if (den <= 1e-12) {
        remaining <- setdiff(1:p, j)
        if (length(remaining) == 0) {
          break
        }
        else {
          next
        }
      }
      s_star <- num / den
      step <- learning.rate * s_star
      beta_old <- beta
      beta[j] <- beta[j] + step

      loss_vec[iter] <- loss(beta)
      if (max(abs(beta - beta_old)) < stop_value) {
        loss_vec <- loss_vec[seq_len(iter)]
        break
      }
    }
    beta[which(abs(beta)<kappa)]=0
    final_selected_indices <- which(abs(beta) > 0)
    list(beta = beta,
         loss = loss_vec,
         final_selected_indices = final_selected_indices
    )
  }

  beta <- boosting_beta(Y_train, Delta_train, X_train, max_iter, learning.rate, kappa=kappa, stop_value)$beta
  index_train  <- as.vector(X_train %*% beta)
  index_target <- as.vector(X_target %*% beta)
  index_diff_matrix <- outer(index_train, index_target, "-")
  Kh_matrix <- dnorm(index_diff_matrix / h) / h

  # Step 3: compute the denominator
  denominator_vector <- colSums(Kh_matrix)

  # Step 4: compute the numerator
  F_star_matrix <- matrix(0, nrow = m, ncol = K)
  colnames(F_star_matrix) <- paste0("NewSubject_", 1:K)
  rownames(F_star_matrix) <- paste0("y_", round(y_vec,3))

  base_ipcw <- Delta_train / G

  for (r in 1:m) {
    current_y <- y_vec[r]
    indicator <- as.numeric(Y_train <= current_y)
    ipcw_vector <- base_ipcw * indicator

    numerator_vector <- as.vector(t(Kh_matrix) %*% ipcw_vector)

    res <- numerator_vector / denominator_vector
    res[is.nan(res)] <- 0

    res <- pmin(res, 1)

    F_star_matrix[r, ] <- res
  }

  est_result = list(beta, F_star_matrix)
  names(est_result) = c("est_beta", "est_F")
  return(est_result)

}


