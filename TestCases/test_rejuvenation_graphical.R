#
# A simple test of the rejuvenation step. Look at the 
# produced plot: does the histogram match the true density?
#

sis = SIS$new(
  draw_from_prior = function(n){
    cbind(runif(n, -5, 5))
  },
  
  prior = function(theta){
    dnorm(theta[,1])
  },
  
  likelihood = function(y, theta){
    dnorm(y[1,1], theta[,1])
  },
  
  n_particles = 6000
)

for(i in 1:10){
  sis$do_rejuvenation()
}

hist(sis$get_iid_sample(), prob = TRUE, breaks = 30)
curve(dnorm(x), add = TRUE, col = "red")
