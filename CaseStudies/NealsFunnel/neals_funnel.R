#
# Neal's infamous funnel. How does the SIS algorithm do? 
# Well, it does not completely capture the funnel, as one might expect.
# From the second marginal distribution (y_coord) one can see that the 
# samples are biased towards the "open end" of the funnel. Probably
# the proposals don't hit the thinner end of the funnel and as a consequence
# it is under-represented in the posterior approximation. Dunno.
#

setwd("~/Desktop/GITRepositories/SequentialImportanceSampling/")
source("sis_r6.R")

# This is from:
# https://beanmachine.org/docs/overview/tutorials/Neals_funnel/NealsFunnel/
funnel = function(x, y){
  dnorm(y, 0, 3) * dnorm(x, 0, exp(y/2))
}

x_coord = seq(-40, 40, length.out = 50)
y_coord = seq(-5, 7.5, length.out = 50)
p = matrix(NaN, ncol = length(x_coord), nrow = length(y_coord))

for(i in 1:length(x_coord)){
  for(j in 1:length(y_coord)){
    p[j,i] = funnel(x_coord[i], y_coord[j])
  }
}

sis = SIS$new(
  draw_from_prior = function(n){
    cbind(
      runif(n, -40, 40),
      runif(n, -5, 10)
    )
  },
  prior = function(theta){
    dunif(theta[,1], -40, 40) * dunif(theta[,2], -5, 10)
  },
  likelihood = function(y, theta){
    funnel(theta[,1], theta[,2])
  },
  1e5,
  list(
    logging = TRUE
  )
)

sis$posterior = function(theta, y){
  funnel(theta[,1], theta[,2])
}

sis$add_observation(0, 
                    force_rejuvenation = TRUE, 
                    force_tempering = TRUE)

theta = sis$get_iid_sample()

contour(y_coord, x_coord, p, levels = seq(0, 0.1, 0.00005))
points(theta[1:1000,2], theta[1:1000,1], col = rgb(1, 0, 0, .3))

plot(x_coord, colSums(p) / sum(colSums(p)) / diff(x_coord[1:2]), type = "l")
points(density(theta[,1]), type = "l", col = "red")

plot(y_coord, rowSums(p) / sum(rowSums(p)) / diff(y_coord[1:2]), type = "l")
points(density(theta[,2]), type = "l", col = "red")

