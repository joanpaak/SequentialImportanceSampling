#
# Negative binomial regression or overdispresed Poisson
# 
# y ~ neg_binom(mu = exp(a + bx), size = c)
# (size is dispresion)
#
# a ~ normal(0, 2)
# b ~ normal(0, 2)
# c ~ gamma(1.5, 0.5)

#### Define functions ####

draw_from_prior = function(n){
  cbind(rnorm(n, 0, 2), rnorm(n, 0, 2), rgamma(n, 1.5, 0.5))
}

prior = function(theta){
  dnorm(theta[,1], 0, 2) * dnorm(theta[,2], 0, 2) * dgamma(theta[,3], 1.5, 0.5)
}

likelihood = function(y, theta){
  dnbinom(y[1,2], size = theta[,3], mu = 
            exp(theta[,1] + theta[,2] * y[1,1]))
}

#### Generate data ####

n = 100
gen_theta = c(-2, 1, 4)
x = runif(n, -5, 5)
r = rnbinom(n, size = gen_theta[3], mu =  exp(gen_theta[1] + x * gen_theta[2]))

y = cbind(x, r)

#### Run SIS ####

sis = SIS$new(
  draw_from_prior = draw_from_prior,
  prior = prior,
  likelihood = likelihood,
  n_particles = 5000
)

for(i in 1:n){
  sis$add_observation(y[i,,drop = FALSE])
}

#### Plot posterior against generating values #### 

theta = sis$get_iid_sample()

x11()
par(mfrow = c(2,2))
for(i in 1:3){
  hist(theta[,i], prob = TRUE, bty = "l",
       main = "")
  abline(v = gen_theta[i], lwd = 2, col = "red")
}

plot(y, bty = "l")

for(i in 1:300){
  curve(exp(theta[i,1] + x * theta[i,2]), add = TRUE, 
        col = rgb(1, 0, 0, 0.05))
}
