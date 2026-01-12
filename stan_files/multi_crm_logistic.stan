data {
  int<lower=0> D;
  array[D] int y;
  array[D] int n;
  vector[D] d1;
  vector[D] d2;
}

parameters {
  real<lower=0> alpha;
  real<lower=0> beta;
}

model {
  // priors
  alpha ~ normal(0, 1);
  beta ~ normal(0, 1);

  // model
  for(i in 1:D){
    y ~ binomial_logit(n, -3 + exp(alpha)*d1[i] + exp(beta)*d2[i]);
  }
}
