# PSIS-LOO using the package LOO
#
# Model 0:
# y ~ Bernoulli(logistic(a))
#
# Model 1:
# y ~ Bernoulli(logistic(a + bx))
#

#### Define functions ####

draw_from_prior_0 = function(n){
  cbind(rnorm(n, 0, 5))
}

prior_0 = function(theta){
  dnorm(theta[,1], 0, 5)
}

likelihood_0 = function(y, theta){
  dbinom(y[1,2], 1, plogis(theta[,1]))
}

#

draw_from_prior_1 = function(n){
  cbind(rnorm(n, 0, 5), rnorm(n, 0, 5))
}

prior_1 = function(theta){
  dnorm(theta[,1], 0, 5) * dnorm(theta[,2], 0, 5)
}

likelihood_1 = function(y, theta){
  dbinom(y[1,2], 1, plogis(theta[,1] + theta[,2] * y[1,1]))
}

#### Setup sequential importance sampling algorithms ####

sis_0 = SIS$new(
  draw_from_prior = draw_from_prior_0,
  prior = prior_0,
  likelihood = likelihood_0,
  n_particles = 1000
)

sis_1 = SIS$new(
  draw_from_prior = draw_from_prior_1,
  prior = prior_1,
  likelihood = likelihood_1,
  n_particles = 1000
)


#### Fit models ####

n = 100
x = runif(n, -5, 5)
r = rbinom(n, 1, plogis(-2 + 3 * x))

y = cbind(x, r)

for(i in 1:n){
  sis_0$add_observation(y[i,,drop = FALSE])
  sis_1$add_observation(y[i,,drop = FALSE])
}

#### Compute and print ELPD ####

log_lik_0 = matrix(NaN, nrow = nrow(theta), ncol = n)
log_lik_1 = matrix(NaN, nrow = nrow(theta), ncol = n)

theta_0 = sis_1$get_iid_sample()
theta_1 = sis_1$get_iid_sample()

for(i in 1:n){
  log_lik_0[,i] = log(likelihood_0(y[i,,drop=FALSE], theta_0))
  log_lik_1[,i] = log(likelihood_1(y[i,,drop=FALSE], theta_1))
}

cat("Expected log predictive density (ELPD) for the two models:\n",
    "mdl_0 : intercept only \nmdl_1 : intercept and slope \n\n",
    "Model   ELPD\nmdl_0  ", l0$estimates[1,1], "\nmdl_1  ", 
    l1$estimates[1,1], sep  ="")

