# Bivariate probit in which the excpected values are linked
# by including interactions in the regression equations:
#
# q_1 = a_1 + b_1 * x_1 + i_1 + x_2  + i_3 * x_1 * x_2
# q_2 = a_2 + b_2 * x_2 + i_2 + x_1  + i_3 * x_1 * x_2
#
# r_1 ~ Bernoulli(Phi(q_1))
# r_2 ~ Bernoulli(Phi(q_2))
#
# Correlation of the bivariate normal distribution is not
# modeled.

#### Generate data ####

n = 100
x1 = runif(n, -5, 5)
x2 = runif(n, -5, 5)

# theta = {a_1, a_2, b_1, b_2, i_1, i_2, i_3}
gen_theta = rnorm(7, 0, 2)

p_1 = pnorm(gen_theta[1] + gen_theta[3] * x1 + 
              gen_theta[5] * x2 + gen_theta[7] * x1 * x2)
p_2 = pnorm(gen_theta[2] + gen_theta[4] * x2 + 
              gen_theta[6] * x1 + gen_theta[7] * x1 * x2)

y = cbind(
  x1, 
  x2,
  rbinom(n, 1, p_1),
  rbinom(n, 1, p_2)
)

#### Define functions for SIS ####

draw_from_prior = function(n){
  theta = cbind(
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2)
  )
  
  return(theta)
}

prior = function(theta){
  return(apply(dnorm(theta, 0, 2), 1, prod))
}

likelihood = function(y, theta){
  p_1 = pnorm(theta[,1] + theta[,3] * y[1,1] + 
                theta[,5] * y[1,2] + theta[,7] * y[1,1] * y[1,2])
  p_2 = pnorm(theta[,2] + theta[,4] * y[1,2] + 
                theta[,6] * y[1,1] + theta[,7] * y[1,1] * y[1,2])
  
  return(dbinom(y[1,3], 1, p_1) * dbinom(y[1,4], 1, p_2))
}

#### Set up SIS and fit model ####

sis = SIS$new(
  draw_from_prior = draw_from_prior,
  prior = prior,
  likelihood = likelihood,
  n_particles = 6000
)

for(i in 1:n){
  sis$add_observation(y[i,,drop=FALSE])
}

#### Plot results ####

theta = sis$get_iid_sample()
plot(NULL, xlim = range(gen_theta), ylim = range(theta),
     xlab = "Generating values", 
     ylab = "Posterior means (90% Crl)",
     bty = "l", family = "serif")
grid()
abline(0, 1, col  ="red", lty = 3)

for(i in 1:ncol(theta)){
  q = quantile(theta[,i], c(0.05, 0.95))
  points(gen_theta[i], mean(theta[,i]), pch = 1)
  lines(c(gen_theta[i], gen_theta[i]), q, lwd = 2, lend = "butt")
}
