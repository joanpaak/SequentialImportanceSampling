#
# Tests for the methods for getting the marginal 
# means and standard deviations of the weighted posterior
#

setwd("~/Desktop/GITRepositories/SequentialImportanceSampling/")
source("sis_r6.R")

sis_1 = SIS$new(
  draw_from_prior = function(n){
    return(cbind(rnorm(n, 0, 1)))
  },
  prior = function(){},
  likelihood = function(){},
  n_particles = 10000
)


sis_2 = SIS$new(
  draw_from_prior = function(n){
    return(cbind(runif(n, -10, 10)))
  },
  prior = function(){},
  likelihood = function(){},
  n_particles = 10000
)

sis_2$w = dnorm(sis_2$theta, 0, 1)
sis_2$w = sis_2$w / sum(sis_2$w)

### ###



cat("Testing with IID sample. ",
    "Mean should be 0.0 and SD 1.0.\n\n",
    "Mean: ", sis_1$get_marginal_mus(), "\n",
    "SD: ", sis_1$get_marginal_sds(), sep = "")

cat("Testing with weighted sample. ",
    "Mean should be 0.0 and SD 1.0.\n\n",
    "Mean: ", sis_2$get_marginal_mus(), "\n",
    "SD: ", sis_2$get_marginal_sds(), sep = "")

