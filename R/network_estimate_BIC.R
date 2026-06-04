network_estimate_BIC = function(Y, delta, X, num = 10,
                                rho_seq = seq(0,0.5,length=10), max_iter = 2000,
                                learning.rate = 0.5, kappa=0.5,
                                stop_value = 0.001) {
  m = length(Y)
  N = 0 # sample size
  for(k in 1:m) {
    N = N + length(Y[[k]])
  }

  if(length(which(rho_seq != 0)) != length(rho_seq)) {se = rho_seq[-which(rho_seq==0)]} else {se = rho_seq}
  bic_network = c()
  for(k in 1:length(se)) {
    est_network = network_estimate(Y = Y, delta = delta, X = X, num = num, rho = se[k],kappa=kappa)
    bic = -2 * (log(det(est_network$pre_matrix)) -
                  sum(diag(est_network$pre_matrix %*%est_network$cov_matrix)) ) + est_network$num_edge*log(N)
    bic_network = c(bic_network, bic)
  }

  opt_rho = se[which(bic_network == min(bic_network))]
  Theta = network_estimate(Y = Y, delta = delta, X = X, num = num, rho = opt_rho, kappa=kappa)$pre_matrix
  num_edge = length(which(Theta!=0)) - m

  est_result = list(bic_network, opt_rho, Theta, num_edge/2)
  names(est_result) = c("bic_seq", "opt_rho",  "pre_matrix", "num_edge")

  return(est_result)

}
