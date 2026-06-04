\name{network_estimate}
\alias{network_estimate}
\title{
The network estimation for multiple survival times
}
\description{
Identifies the network structure among multiple survival times or time-to-event variables, accommodating both multivariate outcomes within a single dataset and data integrated from heterogeneous sources.
}
\usage{
network_estimate(Y, delta, X, num = 10, rho = 0.1, max_iter = 2000,
                 learning.rate = 0.5, kappa=0.5, stop_value = 0.001)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{Y}{A list of multivariate survival times or events across samples, utilized for training the estimated conditional cumulative distribution functions.}
  \item{delta}{A list of censoring indicators for multivariate time-to-event outcomes, used for training the estimated conditional cumulative distribution functions.}
  \item{X}{A list of covariate matrices for the multiple time-to-event processes, used for training the estimated conditional cumulative distribution functions.}
  \item{num}{A positive integer specifying the number of grid points used to evaluate the integral of the estimated cumulative distribution function.}
  \item{rho}{A positive tuning parameter controlling the sparsity of the graphical lasso estimator.}
  \item{max_iter}{A positive integer indicating the total number of boosting iterations to be executed.}
  \item{learning.rate}{A positive step-size parameter (learning rate) that scales the contribution of each boosting iteration.}
  \item{kappa}{A positive thresholding constant used to zero out small estimated coefficients in the \eqn{\beta} estimator.}
  \item{stop_value}{A positive tolerance value used as the convergence criterion for early stopping the boosting procedure.}
}
\details{
This function operates in three sequential steps. It first adopts \code{semi_estimation} to compute the marginal cumulative distribution functions for each time-to-event variable. These estimated distributions are then utilized to evaluate Kendall's tau for pairwise outcomes. Finally, the graphical lasso method is implemented to reconstruct the underlying network structure based on the pairwise association matrix.
}
\value{
\item{cov_matrix}{An \eqn{J \times J} covariance matrix where the elements are determined by the pairwise Kendall's tau coefficients.}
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


net_est = network_estimate(Y = Y, delta = delta, X = X, rho = 0.05)
}
