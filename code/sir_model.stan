functions {
  // SIR ODE system: y[1]=S, y[2]=I, y[3]=R
  // Modern Stan 2.24+ variadic signature — beta, gamma, pop passed directly.
  vector sir_ode(real t,
                 vector y,
                 real beta,
                 real gamma,
                 real pop) {
    real S = y[1];
    real I = y[2];

    vector[3] dydt;
    dydt[1] = -beta * S * I / pop;
    dydt[2] =  beta * S * I / pop - gamma * I;
    dydt[3] =  gamma * I;
    return dydt;
  }
}

data {
  int<lower=1> N_weeks;
  array[N_weeks] int<lower=0> cases;
  real<lower=0> pop;

  // Prior hyperparameters — passed in as data for sensitivity analysis.
  // Baseline values (matching original model):
  //   R0_mu=log(2.0), R0_sigma=0.3
  //   gamma_mu=log(0.5), gamma_sigma=0.3
  //   rho_alpha=2, rho_beta=10
  //   phi_rate=0.5  [Exponential rate parameter; mean = 1/phi_rate = 2]
  //   I0_mu=log(1), I0_sigma=2.0
  //   lambda_rate=0.5
  real          R0_mu;
  real<lower=0> R0_sigma;
  real          gamma_mu;
  real<lower=0> gamma_sigma;
  real<lower=0> rho_alpha;
  real<lower=0> rho_beta;
  real<lower=0> phi_rate;   // Exponential rate; mean = 1/phi_rate
  real          I0_mu;
  real<lower=0> I0_sigma;
  real<lower=0> lambda_rate;
}

transformed data {
  real t0 = 0.0;
  array[N_weeks] real ts;
  for (i in 1:N_weeks) ts[i] = i;
}

parameters {
  real<lower=0>          R0;      // Basic reproduction number
  real<lower=0>          gamma;   // Recovery rate (1 / infectious period)
  real<lower=0, upper=1> rho;     // Reporting rate (fraction of cases detected)
  real<lower=0>          phi;     // Overdispersion parameter for Negative Binomial
  real<lower=1.0>        I0;      // Initial infected individuals at t=0 (bounded >= 1)
  real<lower=0>          lambda;  // Background endemic case rate
}

transformed parameters {
  real beta = R0 * gamma;

  vector[3] y0;
  y0[1] = pop - I0;
  y0[2] = I0;
  y0[3] = 0.0;

  // Modern ode_rk45 call: variadic arguments (beta, gamma, pop) replace
  // the deprecated theta/x_r/x_i arrays. Compatible with Stan >= 2.24.
  array[N_weeks] vector[3] y_sol;
  y_sol = ode_rk45(sir_ode, y0, t0, ts, beta, gamma, pop);

  // Incidence = new infections per week = decrease in susceptibles (flow, not stock)
  array[N_weeks] real incidence;
  incidence[1] = fmax(1e-6, (pop - I0) - y_sol[1][1]);
  for (i in 2:N_weeks) {
    incidence[i] = fmax(1e-6, y_sol[i-1][1] - y_sol[i][1]);
  }

  // Expected cases: epidemic incidence scaled by reporting rate + background
  array[N_weeks] real mu;
  for (i in 1:N_weeks) {
    mu[i] = fmax(1e-6, rho * incidence[i] + lambda);
  }
}

model {
  R0     ~ lognormal(R0_mu,     R0_sigma);
  gamma  ~ lognormal(gamma_mu,  gamma_sigma);
  rho    ~ beta(rho_alpha,      rho_beta);
  phi    ~ exponential(phi_rate);  // phi_rate is the Exponential rate; mean = 1/phi_rate
  I0     ~ lognormal(I0_mu,     I0_sigma);
  lambda ~ exponential(lambda_rate);

  for (i in 1:N_weeks) {
    cases[i] ~ neg_binomial_2(mu[i], phi);
  }
}

generated quantities {
  array[N_weeks] real cases_rep;
  array[N_weeks] real log_lik;

  // Prior draws — match model block priors exactly (used for prior-posterior overlays)
  real R0_prior     = lognormal_rng(R0_mu, R0_sigma);
  real gamma_prior  = lognormal_rng(gamma_mu, gamma_sigma);
  real rho_prior    = beta_rng(rho_alpha, rho_beta);
  real phi_prior    = exponential_rng(phi_rate);
  real I0_prior     = lognormal_rng(I0_mu, I0_sigma);
  real lambda_prior = exponential_rng(lambda_rate);

  for (i in 1:N_weeks) {
    cases_rep[i] = neg_binomial_2_rng(mu[i], phi);
    log_lik[i]   = neg_binomial_2_lpmf(cases[i] | mu[i], phi);
  }
}
