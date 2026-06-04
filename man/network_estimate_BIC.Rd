\name{network_estimate_BIC}
\alias{network_estimate_BIC}
\title{
The Bayesian information criterion for determining the tuning parameter
}
\description{
Implements the Bayesian Information Criterion (BIC) to select the optimal tuning parameter for the graphical lasso method.
}
\usage{
network_estimate_BIC(Y, delta, X, num = 10, rho_seq = seq(0,0.5,length=10),
                     max_iter = 2000, learning.rate = 0.5, kappa=0.5,
                     stop_value = 0.001)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{Y}{A list of multivariate survival times or events across samples, utilized for training the estimated conditional cumulative distribution functions.}
  \item{delta}{A list of censoring indicators for multivariate time-to-event outcomes, used for training the estimated conditional cumulative distribution functions.}
  \item{X}{A list of covariate matrices for the multiple time-to-event processes, used for training the estimated conditional cumulative distribution functions.}
  \item{num}{A positive integer specifying the number of grid points used to evaluate the integral of the estimated cumulative distribution function.}
  \item{rho_seq}{A user-specified numeric vector representing the candidate sequence of tuning parameters for the graphical lasso.}
  \item{max_iter}{A positive integer indicating the total number of boosting iterations to be executed.}
  \item{learning.rate}{A positive step-size parameter (learning rate) that scales the contribution of each boosting iteration.}
  \item{kappa}{A positive thresholding constant used to zero out small estimated coefficients in the \eqn{\beta} estimator.}
  \item{stop_value}{A positive tolerance value used as the convergence criterion for early stopping the boosting procedure.}
}
\details{
The function conducts a grid search across candidate tuning parameters to compute their corresponding BIC scores. By balancing model fit against the number of non-zero edges, it determines the optimal tuning parameter for the graphical lasso algorithm. Users can subsequently pass this optimal parameter into \code{network_estimate} to perform the final network structure detection and visualization.
}
\value{
\item{bic_seq}{A numeric vector of BIC values corresponding to each candidate tuning parameter specified in \code{rho_seq}. The length of this vector matches the length of \code{rho_seq}.}
\item{opt_rho}{The optimal tuning parameter selected via the minimization of the BIC criterion.}
\item{pre_matrix}{An \eqn{J \times J} precision matrix determined by the graphical lasso.}
\item{num_edge}{A positive number of edges in the estimated graph.}
}
\author{
Chen, L.-P.
}

\examples{
library(MASS)
p = 5
J = 5
n = 10

X1 = mvrnorm(n, rep(0, p), diag(1, p))

beta = matrix(0, nrow = p, ncol = J)
for (j in 1:J) {
  beta[sample(1:p, 3), j] <- 1
}

P = matrix(0,J,J)
P[1,2]=1; P[3,4:5]=1
P[2,1]=1; P[4:5,3]=1

diag(P) = max(eigen(P)$value)+0.1
Sigma = cov2cor(solve(P))
Z = mvrnorm(n, mu = rep(0, J), Sigma=Sigma)
U = pnorm(Z)

event = NULL
event[[1]] = -log(1 - U[,1]) / exp(X1 \%*\% beta[,1])
event[[2]] = (-log(1 - U[,2]) /  exp(X1 \%*\% beta[,2]))
event[[3]] = sqrt(-2 * log(1 - U[,3]) / exp(X1\%*\%beta[,3]))
event[[4]] = exp(X1\%*\%beta[,4] + qnorm(U[,4]))
event[[5]] = exp(X1\%*\%beta[,5] + qnorm(U[,5]))


Y = NULL; delta = NULL; X = NULL
for(j in 1:J) {
Y[[j]] = pmin(event[[j]], rexp(n,1))
delta[[j]] = (event[[j]]< rexp(n,1))*1
X[[j]] = X1
}


net_est_bic = network_estimate_BIC(Y = Y, delta = delta, X = X,
                                   rho_seq = seq(0,0.8,length=5))
}

