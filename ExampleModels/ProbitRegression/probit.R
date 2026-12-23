#
# y ~ Bernoulli(Phi(a + bx))
# a ~ Normal(0, 5)
# b ~ Normal(0, 5)

draw_from_prior = function(n){
  cbind(
    rnorm(n, 0, 5),
    rnorm(n, 0, 5)
  )
}

prior = function(theta){
  dnorm(theta[,1], 0, 5) * dnorm(theta[,2], 0, 5)
}

likelihood = function(y, theta){
  dbinom(y[1,2], 1, pnorm(theta[,1] + y[1,1] * theta[,2]))
}


sis = SIS$new(
  draw_from_prior = draw_from_prior,
  prior = prior,
  likelihood = likelihood,
  n_particles = 1000
)

#### Simulate data and estimate posterior ####

gen_theta = draw_from_prior(1)
n = 100

for(i in 1:n){
  x = runif(1, -10, 10)
  y = rbinom(1, 1, pnorm(gen_theta[,1] + x * gen_theta[1,2]))
  sis$add_observation(cbind(x, y))
}

par(mfrow = c(1,1))
plot(sis$get_iid_sample())
abline(v = gen_theta[1], col = "red")
abline(h = gen_theta[2], col = "red")
