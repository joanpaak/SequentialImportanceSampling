# Bivariate probit in which the excpected values are linked
# by including interactions in the regression equations:
#
# q_1 = a_1 + b_1 * x_1 + i_1 + x_2
# q_2 = a_2 + b_2 * x_2 + i_2 + x_1
#
# r ~ Categorical(Phi2(q_1, q_2, rho))
#
# However, note that responses are coded 0 or 1 separately
# on both dimensions. Given that r = (r_1, r_2), this
# correspondence is used where applicable:
#
# r_1 = (0, 0)
# r_2 = (1, 0)
# r_3 = (0, 1)
# r_4 = (1, 1)
#
# Parameters are always in this order:
# theta = (a_1, a_2, b_1, b_2, i_1, i_2, rho)

require(pbivnorm)

#### Generate data ####

# Finds probabilities for response r = (r1, r2).
# Note that the inputs r1 and r2 are assumed to 
# be scalar but the other inputs can, and usually
# will be vectors. 
#
# INPUT
#   r1  : response of 1st dimension, 0 or 1
#   r2  : response of 2nd dimension, 0 or 1
#   q1  : integration limit on 1st dimension
#   q2  : integration limit on 2nd dimension
#   rho : correlation 
get_probabilities = function(r1, r2, q1, q2, rho){
  if(r1 == 0 & r2 == 0){
    pbivnorm::pbivnorm(q1, q2, rho)
  } else if(r1 == 0 & r2 == 1){
    pbivnorm::pbivnorm(q1, -q2, -rho)
  } else if(r1 == 1 & r2  == 0){
    pbivnorm::pbivnorm(-q1, q2, -rho)
  } else if(r1 == 1 & r2 == 1){
    pbivnorm::pbivnorm(-q1, -q2, rho)
  } else {
    stop("Responses must be 0 or 1.")
  }
}

# Generates responses from the model.
#
# INPUT:
#  n  : Number of observations to generate
#  x1 : x values on 1st dimension
#  x2 : x valyes on 2nd dimension
#  theta : vector of generating theta values
# OUTPUT:
#  Matrix of generated responses. Each row 
#  corresponds to a response, each of which
#  is a two-element vector.
gen_responses = function(n, x1, x2, theta){
  if(length(x1) != n | length(x2) != n){
    stop("Error in generating responses: ", 
         "lengths of x1 and x2 must be n.")
  }
  
  r = cbind(rep(NaN, n), rep(NaN, n))
  resp_mat = rbind(c(0, 0), c(1, 0), c(0, 1), c(1, 1))
  
  for(i in 1:n){
    q1 = theta[1] + theta[3] * x1[i] + theta[5] * x2[i]
    q2 = theta[2] + theta[4] * x2[i] + theta[6] * x1[i]
    
    p_vec = pbivnorm::pbivnorm(
      c(q1, -q1, q1, -q1), 
      c(q2, q2, -q2, -q2), 
      c(theta[7], -theta[7], -theta[7], theta[7]))
    
    p_vec[p_vec < 0] = 0
    p_vec = p_vec / sum(p_vec)
    
    r[i,] = resp_mat[sample(1:4, 1, replace = FALSE, p_vec),]
  }
  
  return(r)
}

n = 100
x1 = runif(n, -5, 5)
x2 = runif(n, -5, 5)

gen_theta = c(rnorm(6, 0, 2), runif(1, -0.5, 0.5))
r = gen_responses(n, x1, x2, gen_theta)

y = cbind(x1, x2, r)

#### Define functions for SIS ####

draw_from_prior = function(n){
  theta = cbind(
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    rnorm(n, 0, 2),
    runif(n, -0.5, 0.5)
  )
  
  return(theta)
}

prior = function(theta){
  dnorm(theta[,1], 0, 2) * 
    dnorm(theta[,2], 0, 2) * 
    dnorm(theta[,3], 0, 2) * 
    dnorm(theta[,4], 0, 2) * 
    dnorm(theta[,5], 0, 2) * 
    dnorm(theta[,6], 0, 2) * 
    dunif(theta[,7], -0.5, 0.5)
}

likelihood = function(y, theta){
  q1 = theta[,1] + theta[,3] * y[1,1] + theta[,5] * y[1,2]
  q2 = theta[,2] + theta[,4] * y[1,2] + theta[,6] * y[1,1]
  
  p = get_probabilities(y[1,3], y[1,4], q1, q2, theta[,7])
  
  p[p < 0] = 0.0
  p[p > 1] = 1.0
  
  return(p)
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

x11()
plot(NULL, xlim = range(gen_theta), ylim = range(theta),
     xlab = "Generating values", 
     ylab = "Posterior means (90% Crl)",
     bty = "l", family = "serif")
grid()
abline(0, 1, col  ="red", lty = 3)

# Give intercepts, slopes etc. different colors. Make sure these
# match the legend.
cols = c("black", "black", "red", "red", "blue", "blue", "yellow")

for(i in 1:ncol(theta)){
  q = quantile(theta[,i], c(0.05, 0.95))
  points(gen_theta[i], mean(theta[,i]), pch = 1, col = cols[i])
  lines(c(gen_theta[i], gen_theta[i]), q, lwd = 4, lend = "butt",
        col = cols[i])
}

legend("topleft",
       legend = c("a", "b", "i", "rho"),
       col = c("black", "red", "blue", "yellow"),
       pch = 19)
