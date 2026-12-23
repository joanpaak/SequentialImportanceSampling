# y ~ Bernoulli(Phi(criterion + (x/sigma)^beta))
# criterion ~ Normal(-1, 1)
# sigma ~ Gamma(2, 0.5)
# beta ~ Gamma(3, 3)

draw_from_prior = function(n){
  cbind(
    rnorm(n, -1, 1),
    rgamma(n, 2, 0.5),
    rgamma(n, 3, 3)
  )
}

prior = function(theta){
  dnorm(theta[,1], -1, 1) * dgamma(theta[,2], 2, 0.5) * 
    dgamma(theta[,3], 3, 3)
}

likelihood = function(y, theta){
  dbinom(y[1,2], 1, pnorm(theta[,1] + (y[1,1] / theta[,2])^theta[,3]))
}


sis = SIS$new(
  draw_from_prior = draw_from_prior,
  prior = prior,
  likelihood = likelihood,
  n_particles = 1000
)

#### Simulate data and estimate posterior ####

gen_theta = draw_from_prior(1)
n = 800

for(i in 1:n){
  x = max(0, runif(1, -1, 10))
  y = rbinom(1, 1, pnorm(gen_theta[,1] + (x / gen_theta[,2])^gen_theta[,3]))
  sis$add_observation(cbind(x, y))
}

par(mfrow = c(1, 3))
plot(sis$get_iid_sample()[,1:2])
abline(v = gen_theta[1], col = "red")
abline(h = gen_theta[2], col = "red")

plot(sis$get_iid_sample()[,2:3])
abline(v = gen_theta[2], col = "red")
abline(h = gen_theta[3], col = "red")

plot(sis$get_iid_sample()[,c(1,3)])
abline(v = gen_theta[1], col = "red")
abline(h = gen_theta[3], col = "red")
