data {
  int<lower=0> D;
  array[D] int y;
  array[D] int n;
  array[D] real d;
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
    y[i] ~ binomial_logit(n[i], alpha + beta*d[i]);
  }
}

generated quantities {
  array[D] real p;
  
  for(i in 1:D){
    p[i] = inv_logit(alpha + beta*d[i]);
  }
  
}
