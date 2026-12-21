clear; clc;

% Historical baseline multistart optimization for substrate-side directionality.
% This script keeps k4 = k_4 = 10 and uses the same observable definition
% implemented in inversion_fitfun.m.

rng(1);
nStarts = 20;

t_data = [0,1,3,5,10,20,30,60,90,120];
t_data = t_data(:);

y_data = [0, 0.270675908, 0.303306324, 0.395478284, ...
    0.441046016, 0.453893853, 0.457203333, ...
    0.460674459, 0.467355196, 0.457327075];
y_data = y_data(:);

global ksub S_tot E_tot
S_tot = input('Enter inversion substrate concentration, in nM: ');
E_tot = input('Enter protein concentration, in nM: ');

% Upstream binding and dissociation parameters from Shoura et al. (2012).
ksub = [13 4 14 0.29];

model_types = {
    'free_all'
    'synapsis_dominant'
    'unsynapsis_dominant'
};

options = optimoptions('lsqcurvefit', ...
    'Display', 'off', ...
    'MaxFunctionEvaluations', 5000, ...
    'MaxIterations', 1000);

output_dir = 'historical_fit_outputs';
results_file = fullfile(output_dir, 'k3_direction_sensitivity_results.csv');
best_file = fullfile(output_dir, 'k3_direction_sensitivity_best.csv');

output_dir_newly_created = false;
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
    output_dir_newly_created = true;
end

if exist(results_file, 'file') && ~output_dir_newly_created
    error('Output file already exists: %s. Delete or rename it before rerunning to avoid overwriting results.', results_file);
end

if exist(best_file, 'file') && ~output_dir_newly_created
    error('Output file already exists: %s. Delete or rename it before rerunning to avoid overwriting results.', best_file);
end

nModels = numel(model_types);
nRows = nModels * nStarts;

model_type = strings(nRows, 1);
start_id = nan(nRows, 1);
fitted_k3 = nan(nRows, 1);
fitted_k_3 = nan(nRows, 1);
fitted_k5 = nan(nRows, 1);
fitted_k_5 = nan(nRows, 1);
rss = nan(nRows, 1);
exitflag = nan(nRows, 1);

row_idx = 0;

for model_idx = 1:nModels
    current_model_type = model_types{model_idx};
    [q_lb, q_ub] = k3_direction_parameter_bounds(current_model_type);

    for i = 1:nStarts
        row_idx = row_idx + 1;

        q0 = q_lb + rand(size(q_lb)) .* (q_ub - q_lb);

        fprintf('\nModel %s: start %d of %d\n', ...
            current_model_type, i, nStarts);

        [q_fit, resnorm, ~, exitflag_i] = lsqcurvefit( ...
            @(q, t) k3_direction_fitfun(q, t, current_model_type), ...
            q0, t_data, y_data, q_lb, q_ub, options);

        x_fit = k3_direction_parameters_to_x(q_fit, current_model_type);

        model_type(row_idx) = string(current_model_type);
        start_id(row_idx) = i;
        fitted_k3(row_idx) = x_fit(1);
        fitted_k_3(row_idx) = x_fit(2);
        fitted_k5(row_idx) = x_fit(5);
        fitted_k_5(row_idx) = x_fit(6);
        rss(row_idx) = resnorm;
        exitflag(row_idx) = exitflag_i;
    end
end

results = table( ...
    model_type, ...
    start_id, ...
    fitted_k3, ...
    fitted_k_3, ...
    fitted_k5, ...
    fitted_k_5, ...
    rss, ...
    exitflag);

writetable(results, results_file);

best_rows = table();

for model_idx = 1:nModels
    current_model_type = string(model_types{model_idx});
    rows_for_model = results.model_type == current_model_type;
    subset = results(rows_for_model, :);
    [~, best_subset_idx] = min(subset.rss);
    best_rows = [best_rows; subset(best_subset_idx, :)]; %#ok<AGROW>
end

writetable(best_rows, best_file);

fprintf('\nBest row by k3/k_3 direction model:\n');
disp(best_rows);

fprintf('Overall RSS range: min = %.12g, max = %.12g\n', ...
    min(results.rss), max(results.rss));
fprintf('Wrote k3 direction sensitivity results to %s\n', results_file);
fprintf('Wrote best rows to %s\n', best_file);

function [q_lb, q_ub] = k3_direction_parameter_bounds(model_type)

    switch model_type
        case 'free_all'
            q_lb = [0, 0, 0, 0];
            q_ub = [10, 10, 10, 10];

        case 'synapsis_dominant'
            % q = [a, b_fraction, k5, k_5], where b = b_fraction * (10 - a).
            % k_3 = a, k3 = a + b.
            % Use a + b <= 10 by bounding each component conservatively
            % through the mapping in k3_direction_parameters_to_x.
            q_lb = [0, 0, 0, 0];
            q_ub = [10, 1, 10, 10];

        case 'unsynapsis_dominant'
            % q = [a, b_fraction, k5, k_5], where b = b_fraction * (10 - a).
            % k3 = a, k_3 = a + b.
            % Use a + b <= 10 by bounding each component conservatively
            % through the mapping in k3_direction_parameters_to_x.
            q_lb = [0, 0, 0, 0];
            q_ub = [10, 1, 10, 10];

        otherwise
            error('Unknown model type: %s', model_type);
    end

end

function sim_fraction = k3_direction_fitfun(q, t, model_type)

    x = k3_direction_parameters_to_x(q, model_type);
    sim_fraction = inversion_fitfun(x, t);

end

function x = k3_direction_parameters_to_x(q, model_type)

    k4_fixed = 10;
    k_4_fixed = 10;

    switch model_type
        case 'free_all'
            k3 = q(1);
            k_3 = q(2);
            k5 = q(3);
            k_5 = q(4);

        case 'synapsis_dominant'
            a = q(1);
            b_fraction = q(2);
            b = b_fraction * (10 - a);
            k_3 = a;
            k3 = a + b;
            k5 = q(3);
            k_5 = q(4);

        case 'unsynapsis_dominant'
            a = q(1);
            b_fraction = q(2);
            b = b_fraction * (10 - a);
            k3 = a;
            k_3 = a + b;
            k5 = q(3);
            k_5 = q(4);

        otherwise
            error('Unknown model type: %s', model_type);
    end

    x = [k3, k_3, k4_fixed, k_4_fixed, k5, k_5];

end
