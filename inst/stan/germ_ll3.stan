// Hierarchical log-logistic time-to-event model for germination assays
// (LL.3 with a non-germinable fraction), interval- and right-censored counts.
//   F(t) = d * inv_logit( b * (log t - log e) )
// Curve-level parameters (one curve per treatment level) on transformed scales,
// with random effects of the experimental unit (Petri dish) on logit(d) and log(e).
data {
  int<lower=1> N;                       // rows with count > 0
  int<lower=1> K;                       // curves (treatment levels)
  int<lower=1> J;                       // experimental units
  array[J] int<lower=1, upper=K> curve; // curve of each unit
  array[N] int<lower=1, upper=J> unit;  // unit of each row
  vector<lower=0>[N] tb;                // timeBef
  vector<lower=0>[N] ta;                // timeAf (ignored where right = 1)
  array[N] int<lower=0, upper=1> right; // 1 = final row (timeAf = Inf)
  array[N] int<lower=0> count;
  int<lower=0> P;                       // probabilities for the quantiles
  vector<lower=0, upper=1>[P] probs;
  vector[2] p_logit_d;                  // prior mean, sd
  vector[2] p_log_e;
  vector[2] p_log_b;
  real<lower=0> p_sigma_d;              // half-normal scales
  real<lower=0> p_sigma_e;
}
parameters {
  vector[K] mu_d;                       // logit d, median unit
  vector[K] mu_e;                       // log e
  vector[K] mu_b;                       // log b
  real<lower=0> sigma_d;
  real<lower=0> sigma_e;
  vector[J] z_d;
  vector[J] z_e;
}
transformed parameters {
  vector[J] ld = mu_d[curve] + sigma_d * z_d;
  vector[J] le = mu_e[curve] + sigma_e * z_e;
}
model {
  mu_d ~ normal(p_logit_d[1], p_logit_d[2]);
  mu_e ~ normal(p_log_e[1], p_log_e[2]);
  mu_b ~ normal(p_log_b[1], p_log_b[2]);
  sigma_d ~ normal(0, p_sigma_d);
  sigma_e ~ normal(0, p_sigma_e);
  z_d ~ std_normal();
  z_e ~ std_normal();
  for (n in 1:N) {
    int j = unit[n];
    real ldd = log_inv_logit(ld[j]);
    real b = exp(mu_b[curve[j]]);
    real lFb = tb[n] > 0 ? ldd + log_inv_logit(b * (log(tb[n]) - le[j])) : negative_infinity();
    real lp;
    if (right[n] == 1) {
      lp = log1m_exp(lFb);
    } else {
      real lFa = ldd + log_inv_logit(b * (log(ta[n]) - le[j]));
      lp = tb[n] > 0 ? log_diff_exp(lFa, lFb) : lFa;
    }
    target += count[n] * lp;
  }
}
generated quantities {
  vector[K] d = inv_logit(mu_d);
  vector[K] e = exp(mu_e);
  vector[K] b = exp(mu_b);
  // non-restricted quantiles for the median unit (+Inf = never reached)
  matrix[K, P] tq;
  vector[J] log_lik = rep_vector(0, J);
  for (k in 1:K) for (p in 1:P)
    tq[k, p] = probs[p] < d[k] ? exp(mu_e[k] - log(d[k] / probs[p] - 1) / b[k])
                               : positive_infinity();
  for (n in 1:N) {
    int j = unit[n];
    real ldd = log_inv_logit(ld[j]);
    real bb = exp(mu_b[curve[j]]);
    real lFb = tb[n] > 0 ? ldd + log_inv_logit(bb * (log(tb[n]) - le[j])) : negative_infinity();
    real lp;
    if (right[n] == 1) lp = log1m_exp(lFb);
    else {
      real lFa = ldd + log_inv_logit(bb * (log(ta[n]) - le[j]));
      lp = tb[n] > 0 ? log_diff_exp(lFa, lFb) : lFa;
    }
    log_lik[j] += count[n] * lp;
  }
}
