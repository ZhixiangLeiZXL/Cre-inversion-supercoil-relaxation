% Normalized rate profiles for Figure 9A

% Single-exponential fit parameters (time in min)
a_relax = 1.7939;
b_relax = 0.1060;

a_inv = 44.8998;
b_inv = 0.5680;

t = linspace(0, 120, 200);

% Time derivatives of the fitted functions
rate_relax = abs(-a_relax * b_relax * exp(-b_relax * t));
rate_inversion = a_inv * b_inv * exp(-b_inv * t);

% Independent normalization
rate_relax_norm = rate_relax / max(rate_relax);
rate_inversion_norm = rate_inversion / max(rate_inversion);

% Columns: time (min), normalized relaxation rate, normalized inversion rate
output_data = [t(:), rate_relax_norm(:), rate_inversion_norm(:)];

csvwrite('normalized_rates.csv', output_data);
