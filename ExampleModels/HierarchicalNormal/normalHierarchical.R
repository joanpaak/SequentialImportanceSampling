# A simple hierarhical model in which each observation comes from
# normal distribution with it's associated groups mean and variance 1.0.
#
# y_ij ~ normal(mu_i, 1.0)
# mu_i ~ normal(mu_group, sigma_group)
# mu_group ~ normal(0, 1)
# sigma_group ~ gamma(3, 1)

# Number of groups and number of observations per group
# are defined here as global variables: that way it is 
# easier to vary them and generate different kinds of
# data sets.

N_GROUPS = 5
N_PER_GROUP = 10

#### Generate data #####

mu_group = rnorm(1, 0, 1)
sd_group = rgamma(1, 3, 1)
mus = rnorm(N_GROUPS, mu_group, sd_group)

y = cbind(
  rep(1:N_GROUPS, each = N_PER_GROUP),
  rnorm(N_GROUPS * N_PER_GROUP, 
        rep(mus, each = N_PER_GROUP),
        1.0)
)

#### Define unctions for the SIS algorithm ####

draw_from_prior = function(n){
  theta = matrix(NaN, ncol = N_GROUPS + 2, nrow = n)
  theta[,1] = rnorm(n, 0, 1)
  theta[,2] = rgamma(n, 3, 1)
  
  for(i in 3:(N_GROUPS + 2)){
    theta[,i] = rnorm(n, theta[,1], theta[,2])
  }
  
  return(theta)
}

prior = function(theta){
  pr = dnorm(theta[,1], 0, 1) * dgamma(theta[,2], 3, 1)
  inds = which(pr > 0)
  
  for(i in 3:(N_GROUPS + 2)){
    pr[inds] = pr[inds] * dnorm(theta[inds,i], theta[inds,1], theta[inds,2])
  }
  pr[-inds] = 0
  
  return(pr)
}

likelihood = function(y, theta){
  lh = rep(1, nrow(theta))
  
  lh = lh * dnorm(y[1,2], theta[,y[1,1] + 2], 1.0)
  
  return(lh)
}

#### Initialize and run SIS algorithm ####

sis = SIS$new(
  draw_from_prior = draw_from_prior,
  prior = prior,
  likelihood = likelihood,
  n_particles = 2000
)

for(i in 1:nrow(y)){
  sis$add_observation(y[i,,drop=FALSE])
}

#### Plot results ####

x11()
par(mfrow = c(1,2))
theta = sis$get_iid_sample()[,3:(N_GROUPS + 2)]

plot(NULL, xlim = range(mus), ylim = range(theta), 
     bty = "l", pch = 19,
     xlab = "Generating value", 
     ylab = "Posterior mean (90% Crl)", 
     family = "serif",
     main = "Group means")

for(i in 1:ncol(theta)){
  q = quantile(theta[,i], c(0.05, 0.95))
  points(mus[i], mean(theta[,i]), pch = 19)
  lines(c(mus[i], mus[i]), q, lwd = 3, lend = "butt")
}

abline(0, 1, lty = 3)
grid()

plot(sis$get_iid_sample()[,1:2], bty = "l",
     main = "Group level parameters",
     xlab = expression(mu[group]), ylab = expression(sigma[group]),
     col = rgb(0, 0, 0, 0.2), family = "serif")
points(mu_group, sd_group, col  = "red", pch = 19)
abline(v = mu_group, col  = "red", lty = 2)
abline(h = sd_group, col  = "red", lty = 2)
