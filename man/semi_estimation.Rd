\name{semi_estimation}
\alias{semi_estimation}
\title{
Estimation of the cumulative distribution function of the survival time given the covariates.
}
\description{
Implements a gradient boosting algorithm to select informative covariates and marginally estimate the conditional cumulative distribution functions of survival times. Based on the fitted model, this function further evaluates predicted cumulative distribution values for user-specified survival times and covariate profiles.
}
\usage{
semi_estimation(y_vec, X_target, Y_train, Delta_train, X_train, max_iter = 2000,
                learning.rate = 0.5, kappa=0.5, stop_value = 0.001)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{y_vec}{A user-specified numeric vector or matrix at which the estimated conditional cumulative distribution function is to be evaluated.}
  \item{X_target}{A user-specified matrix or data frame of new covariate profiles, used for evaluating the estimated conditional cumulative distribution function.}
\item{Y_train}{A list of multivariate survival times or events across samples, utilized for training the estimated conditional cumulative distribution functions.}
  \item{Delta_train}{A list of censoring indicators for multivariate time-to-event outcomes, used for training the estimated conditional cumulative distribution functions.}
  \item{X_train}{A list of covariate matrices for the multiple time-to-event processes, used for training the estimated conditional cumulative distribution functions.}
  \item{max_iter}{A positive integer indicating the total number of boosting iterations to be executed.}
  \item{learning.rate}{A positive step-size parameter (learning rate) that scales the contribution of each boosting iteration.}
  \item{kappa}{A positive thresholding constant used to zero out small estimated coefficients in the \eqn{\beta} estimator.}
  \item{stop_value}{A positive tolerance value used as the convergence criterion for early stopping the boosting procedure.}
}
\details{
The function executes a semi-parametric boosting approach to identify critical risk factors and marginally estimate the conditional cumulative distribution function. After finalizing the optimization process, the resulting estimator can be further queried by the user. By passing designated survival times and new covariate matrices into the corresponding arguments, the function computes the predicted marginal cumulative probabilities, facilitating flexible post-estimation analysis.
}
\value{
\item{est_beta}{A \eqn{p}-dimensional numeric vector containing the estimated coefficients (estimates) for the covariates.}
\item{est_F}{A numeric matrix of the estimated conditional cumulative distribution function values, evaluated at the specified survival time-points \code{y_vec} and covariate profiles \code{X_target}.}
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

semi_est = semi_estimation(y_vec = seq(0.1,max(Y[[J]]),length=10), X_target = X[[J]],
     Y_train = Y[[J]], Delta_train = delta[[J]], X_train = X[[J]])

}
