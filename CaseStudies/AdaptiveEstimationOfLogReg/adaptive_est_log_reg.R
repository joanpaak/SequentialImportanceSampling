#
# Adaptive estimation of logistic regression.
#
# Given that we have a "running" fit we can use that to choose
# values of the x variable in such a way to minimize posterior
# entropy; or in other words, maximize information gain. If we 
# imagine x being some sort of physical signal strength, it
# can be conceptualized as log intensity, but it should be 
# noted that this example is not intended as a realistic simulation
# of any psychophysical procedure, there should be catch trials and
# perhaps lapses and so on. The intention here is merely to demsontrate
# adaptive estimation in familiar context: logistic regression.
#
# Optimisation algorihtm is used for choosing the value of x 
# on each trial. 
# Things go like this:
#
# 1) Instantiate the sis object
# On each trial:
#  1) Using the current sis object, find x that maximizes expecetd info gain
#  2) Using the selected x observe a response (0/1)
#  3) Given the observed x and y, update the sis object
#
# Lastly some plots are drawn.

#### Define functions ####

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
  dbinom(y[1,2], 1, plogis(theta[,1] + y[1,1] * theta[,2]))
}

# Information gain for the x variable given 
# the current prior as approximated in the sis object.
# INPUT:
#   x : x variable for which to calculate information gain
#   sis : a SIS object
information_gain = function(x, sis){
  p_1 = plogis(sis$theta[,1] + x * sis$theta[,2])
  p_0 = 1 - p_1
  p_mat = cbind(p_1, p_0)
  
  conditional_entropy = sum(sis$w * -rowSums(p_mat * log(p_mat), 
                                            na.rm = TRUE), na.rm = TRUE)
  marginal_p = c(sum(sis$w * p_0), sum(sis$w * p_1))
  marginal_entropy = -sum(marginal_p * log(marginal_p), na.rm = TRUE)
  
  return(marginal_entropy - conditional_entropy)
}

#### Simulate data ####

n = 100
y = matrix(NaN, ncol  = 2, nrow = n)
gen_theta = draw_from_prior(1)

sis = SIS$new(
  draw_from_prior = draw_from_prior,
  prior = prior, 
  likelihood = likelihood,
  n_particles = 1000
)

for(i in 1:n){
  y[i,1] = optimise(information_gain, interval = c(-10, 10), sis = sis,
           maximum = TRUE)$maximum
  y[i,2] = rbinom(1, 1, plogis(gen_theta[1] + gen_theta[2] * y[i,1]))
  sis$add_observation(y[i,,drop = FALSE])
  
}

x11()
par(mfrow = c(2, 2))
plot(y, bty = "l", xlab = "log(Intensity)", bty = "l",
     ylab = "P(R = 1) & Responses",
     main = "Responses & generating function")
curve(plogis(gen_theta[1] + x * gen_theta[2]), add = TRUE)

plot(y[,1], ylab = "log(Intensity)",
     xlab = "Trial", bty = "l", pch = 19,
     main = "Choices of x variable")
abline(h = 0, lty = 3)

plot(sis$get_iid_sample(), bty = "l",
     xlab = "Intercept", ylab = "Slope",
     main = "Posterior samples & generating values")
abline(h =  gen_theta[2], v = gen_theta[1], col  ="red", lty = 2)

x = cbind(seq(-10, 10, 0.1))
ig =  apply(x, 1, function(x) information_gain(x, sis))

plot(x, ig, type = "l", main = "Information gain function \n after last trial",
     ylab = "Information gain", xlab = "log(Intensity)", bty = "l")

