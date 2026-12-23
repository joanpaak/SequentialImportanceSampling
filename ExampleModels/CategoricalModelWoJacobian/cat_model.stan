/*
N = Number of observations.
*/
data{
  int N;
  array[N] int y;
}

parameters{
  real mu_1;
  real mu_2;
}

model{
  vector[3] phi;
  mu_1 ~ normal(-1, 1);
  mu_2 ~ normal(1, 1);
  
  phi[1] = logistic_cdf(mu_1 | 0, 1);
  phi[2] = logistic_cdf(mu_1 + exp(mu_2) | 0, 1) - phi[1];
  phi[3] = 1 - (phi[1] + phi[2]);
  
  y ~ categorical(phi);
}
