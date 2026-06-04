network_estimate = function(Y, delta, X, num = 10, rho = 0.1, max_iter = 2000,
                            learning.rate = 0.5, kappa=0.5, stop_value = 0.001) {
  m = length(Y)
  DM = diag(1,m)
  for(i in 1:(m-1)) {
    for(j in (i+1):m) {
      X_new_targets = rbind(X[[i]], X[[j]])
      #y_grids = c(Y[[i]],Y[[j]])
      #num = 10# length(y_grids)
      y_grids = seq(0, max(c(Y[[i]],Y[[j]])), length = num)
      u1 <- semi_estimation(
        y_vec = y_grids,
        X_target = X_new_targets,
        Y_train = Y[[i]],
        Delta_train = delta[[i]],
        X_train = X[[i]],
        max_iter,
        learning.rate,
        kappa=kappa,
        stop_value
      )$est_F
      ####
      u2 <- semi_estimation(
        y_vec = y_grids,
        X_target = X_new_targets,
        Y_train = Y[[j]],
        Delta_train = delta[[j]],
        X_train = X[[j]],
        max_iter,
        learning.rate,
        kappa=kappa,
        stop_value
      )$est_F
      Rho = c()
      for(k in 1:num) {
        u1k = as.vector(u1[k,])
        u2k = as.vector(u2[k,])
        sd_u1 <- sd(u1k); sd_u2 <- sd(u2k)
        if (sd_u1 == 0 || sd_u2 == 0) {  k_tau <- 0}
        else {  k_tau <- cor(u1k, u2k, method = "kendall") }
        Rho = c(Rho, (6/pi)*asin(k_tau / 2) )
      }
      DM[i,j] = mean(Rho); DM[j,i] = mean(Rho)
    }
  }

  Theta = glasso(DM, rho=rho)$wi
  num_edge = length(which(Theta!=0)) - m

  est_result = list(DM, Theta, num_edge/2)
  names(est_result) = c("cov_matrix", "pre_matrix", "num_edge")


  return(est_result)

}
