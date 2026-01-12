data {
  int<lower=0> D;
  array[D] int y;
  array[D] int n;
  array[D] real d;
}

parameters {
  real theta;
}

model {
  // prior
  theta ~ normal(0, 1);

  // model
  for(i in 1:D){
    y[i] ~ binomial_logit(n[i], -3 + exp(theta)*d[i]);
  }
}

generated quantities {
  array[D] real od;
  
  for(i in 1:D){
    od[i] = inv_logit(-3 + exp(theta)*d[i]) > 0.35;
  }
  
}
