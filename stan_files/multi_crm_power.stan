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
  alpha ~ exponential(1);
  beta ~ exponential(1);

  // model
  y ~ binomial(n, 1.0 - pow(1.0-d1, alpha).*pow(1.0-d2, beta));
}
