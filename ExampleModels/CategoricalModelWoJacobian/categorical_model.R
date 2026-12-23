# CATEGORICAL MODEL
#
# This example demonstrates a situation in which transformations
# are necessary for the rejuvenation step: it is almost certain that
# no proper unit simplexes are sampled. 
#
# Note that the functions for the transformations are not the most 
# efficient, focus is more on clarity.
#
# A Stan program is supplied for testing the convergence of the
# algorithm to the correct posterior.

#### FUNCTIONS #####

# Transform vector into unit simplex.
# INPUT:
#   y  : vector on unconstrained scale
# OUTPUT:
#   unit simplex 
transformToUnitVector = function(y){
  x = y
  K = length(x) + 1
  x[2:(K - 1)] = exp(x[2:(K - 1)])
  x = cumsum(x)
  
  p = rep(0, K)
  
  # The first and the last values:
  p[1] = plogis(x[1])
  p[K] = 1 - plogis(x[K-1])
  
  for(i in 2:(K - 1)){
    p[i] = plogis(x[i]) - plogis(x[i - 1])
  }
  
  return(p)
}

draw_from_prior = function(n){
  theta = cbind(
    rnorm(n, -1, 1),
    rnorm(n, 1, 1)
  )
  return(theta)
}

# Prior probability distribution
prior = function(theta){
  prior_prob = dnorm(theta[,1], -1, 1) * dnorm(theta[,2], 1, 1)
  
  return(prior_prob)
}

likelihood = function(y, theta){
  p = matrix(NaN, nrow = nrow(theta), ncol = ncol(theta) + 1)
  for(i in 1:nrow(theta)){
    p[i,] = transformToUnitVector(theta[i,])
  }
  
  return(p[,y[1,1]])
}

#### INSTANTIATE IMPORTANCE SAMPLING AND ADD DATA ####

sis = SIS$new(
  draw_from_prior = draw_from_prior,
  prior = prior,
  likelihood = likelihood,
  n_particles = 2e3,
  opt = list(
    logging = TRUE
  )
)

gen_theta = rnorm(2, c(-1, 1), 1)
gen_p = transformToUnitVector(gen_theta)
n = 50
y = sample(1:length(gen_p), n, TRUE, gen_p)

for(i in 1:n){
  sis$add_observation(y[i])
}

theta = sis$get_iid_sample()

plot(rep(c(1, 2), each = sis$n_particles) + 
       runif(sis$n_particles * 2, -0.25, 0.25), c(theta[,1], theta[,2]),
     ylim = range(c(theta[,1], theta[,2], gen_theta)))
points(c(1, 2), gen_theta, col = "red", pch = 19)

#### ####

stan_mdl = cmdstanr::cmdstan_model("cat_model.stan")
stan_fit = stan_mdl$sample(
  data = list(
    y = sis$y[,1],
    N = n
  )
)

theta_stan = stan_fit$draws(variables = c("mu_1", "mu_2"), format = "matrix")

plot(density(theta_stan[,1]))
points(density(theta[,1]), type = "l", col  ="red")

plot(density(theta_stan[,2]))
points(density(theta[,2]), type = "l", col  ="red")
