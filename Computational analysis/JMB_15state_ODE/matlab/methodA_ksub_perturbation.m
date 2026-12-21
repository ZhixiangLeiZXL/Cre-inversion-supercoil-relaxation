clear; clc; close all;

global ksub S_tot E_tot

% Supplementary Figure 7C-D. Upstream rate and ratio perturbations without refitting.
% Ratio constraints hold the sum of the corresponding numerical parameter values fixed.

%% ---------- Output folder ----------
output_dir = 'Panel_ksub_extremes_combined_outputs';

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% ---------- Global constants ----------
S_tot = 3.16;
E_tot = 102.71;

% Baseline literature / fixed binding-unbinding parameters
ksub_best = [13, 4, 14, 0.29];   % [k1, k_{-1}, k2, k_{-2}]

K1_best = ksub_best(1) / ksub_best(2);   % k1 / k_{-1}
K2_best = ksub_best(3) / ksub_best(4);   % k2 / k_{-2}

K1_sum_best = ksub_best(1) + ksub_best(2);
K2_sum_best = ksub_best(3) + ksub_best(4);

%% ---------- Best-fit downstream parameters ----------
% Keep these fixed for Method A
x_best = [
    3.957210476, ...
    9.41099289942717, ...
    10, ...
    10, ...
    0.157481797631128, ...
    0.298085874473318
];

%% ---------- Experimental data ----------
t_data = [0,1,3,5,10,20,30,60,90,120]';
t_fine = linspace(0, max(t_data), 800)';

replicate_percentages = [
    0, 0, 0
    35.34734257, 16.01828786, 29.83714189
    33.90923996, 20.05393194, 37.02872531
    36.73933352, 36.71437437, 45.18977734
    39.68953045, 46.24425080, 46.38002347
    38.58128676, 52.63003258, 44.95683645
    38.91096142, 53.38620010, 44.86383826
    38.08205290, 55.83649359, 44.28379113
    41.55910437, 52.74524452, 45.90220985
    42.28066189, 52.94867792, 41.96878272
];

mean_percent = mean(replicate_percentages, 2);
sd_percent   = std(replicate_percentages, 0, 2);
sem_percent  = sd_percent ./ sqrt(size(replicate_percentages, 2));
mean_fraction = mean_percent ./ 100;

% Error bar type
errorBarType = "SEM";

switch upper(errorBarType)
    case "SEM"
        err_percent = sem_percent;
        expLabel = 'Experimental mean \pm SE';
    case "SD"
        err_percent = sd_percent;
        expLabel = 'Experimental mean \pm SD';
    otherwise
        error('errorBarType must be "SEM" or "SD".');
end
% Define scenarios: only extremes + baseline

scenarios = struct('Name', {}, 'Group', {}, 'Label', {}, 'Description', {}, ...
                   'ksub', {}, 'x', {});

% ---------- Baseline ----------
scenarios = addScenario(scenarios, ...
    "baseline", ...
    "baseline", ...
    "Baseline", ...
    "Baseline parameters", ...
    ksub_best, ...
    x_best);

% ---------- all k1, k_{-1}, k2, k_{-2} together ----------
global_factors = [0.01, 100];

for f = global_factors
    ksub_new = ksub_best * f;

    labelText = sprintf('all k_1, k_{-1}, k_2, k_{-2} \\times %g', f);
    nameText = sprintf('all_rates_%g', f);
    descText = sprintf('All k1, k_{-1}, k2, k_{-2} scaled by %g', f);

    scenarios = addScenario(scenarios, ...
        string(nameText), ...
        "all_rates", ...
        string(labelText), ...
        string(descText), ...
        ksub_new, ...
        x_best);
end

% ---------- k1/k_{-1} ratio extremes ----------
K1_ratio_factors = [0.01, 100];

for f = K1_ratio_factors
    K1_new = K1_best * f;

    kminus1_new = K1_sum_best / (1 + K1_new);
    k1_new      = K1_sum_best * K1_new / (1 + K1_new);

    ksub_new = ksub_best;
    ksub_new(1) = k1_new;
    ksub_new(2) = kminus1_new;

    labelText = sprintf('k_1/k_{-1} \\times %g', f);
    nameText = sprintf('K1_ratio_%g', f);
    descText = sprintf('k1/k_{-1} ratio changed by factor %g with k1 + k_{-1} fixed', f);

    scenarios = addScenario(scenarios, ...
        string(nameText), ...
        "K1_ratio", ...
        string(labelText), ...
        string(descText), ...
        ksub_new, ...
        x_best);
end

% ---------- k2/k_{-2} ratio extremes ----------
K2_ratio_factors = [0.01, 100];

for f = K2_ratio_factors
    K2_new = K2_best * f;

    kminus2_new = K2_sum_best / (1 + K2_new);
    k2_new      = K2_sum_best * K2_new / (1 + K2_new);

    ksub_new = ksub_best;
    ksub_new(3) = k2_new;
    ksub_new(4) = kminus2_new;

    labelText = sprintf('k_2/k_{-2} \\times %g', f);
    nameText = sprintf('K2_ratio_%g', f);
    descText = sprintf('k2/k_{-2} ratio changed by factor %g with k2 + k_{-2} fixed', f);

    scenarios = addScenario(scenarios, ...
        string(nameText), ...
        "K2_ratio", ...
        string(labelText), ...
        string(descText), ...
        ksub_new, ...
        x_best);
end

%% ---------- Convert scenarios to arrays ----------
nScenario = numel(scenarios);

scenarioNames = strings(nScenario,1);
scenarioGroups = strings(nScenario,1);
scenarioLabels = strings(nScenario,1);
scenarioDescriptions = strings(nScenario,1);
scenarioKsub = nan(nScenario,4);
scenarioX = nan(nScenario,6);

for i = 1:nScenario
    scenarioNames(i) = scenarios(i).Name;
    scenarioGroups(i) = scenarios(i).Group;
    scenarioLabels(i) = scenarios(i).Label;
    scenarioDescriptions(i) = scenarios(i).Description;
    scenarioKsub(i,:) = scenarios(i).ksub;
    scenarioX(i,:) = scenarios(i).x;
end
% Simulate all scenarios

modelData_fraction = nan(numel(t_data), nScenario);
modelData_percent  = nan(numel(t_data), nScenario);

modelFine_fraction = nan(numel(t_fine), nScenario);
modelFine_percent  = nan(numel(t_fine), nScenario);

for i = 1:nScenario
    ksub = scenarioKsub(i,:);   % critical: update global ksub
    x = scenarioX(i,:);

    modelData_fraction(:,i) = inversion_fitfun(x, t_data);
    modelFine_fraction(:,i) = inversion_fitfun(x, t_fine);

    modelData_percent(:,i) = modelData_fraction(:,i) * 100;
    modelFine_percent(:,i) = modelFine_fraction(:,i) * 100;
end

% reset baseline
ksub = ksub_best;
% Calculate RSS

RSS_fraction2 = nan(nScenario,1);
RSS_percent2  = nan(nScenario,1);
RelativeRSS   = nan(nScenario,1);

WeightedRSS_SD = nan(nScenario,1);
RelativeWeightedRSS_SD = nan(nScenario,1);

RMSE_percent = nan(nScenario,1);
MaxAbsResidual_percent = nan(nScenario,1);
Final120_percent = nan(nScenario,1);

for i = 1:nScenario

    residual_fraction = modelData_fraction(:,i) - mean_fraction;
    residual_percent  = modelData_percent(:,i) - mean_percent;

    RSS_fraction2(i) = sum(residual_fraction.^2, 'omitnan');
    RSS_percent2(i)  = sum(residual_percent.^2, 'omitnan');

    RMSE_percent(i) = sqrt(mean(residual_percent.^2, 'omitnan'));
    MaxAbsResidual_percent(i) = max(abs(residual_percent), [], 'omitnan');

    Final120_percent(i) = modelData_percent(t_data == 120, i);

    valid_weight = isfinite(sd_percent) & sd_percent > 0 & isfinite(residual_percent);

    if any(valid_weight)
        weightedResidual = residual_percent(valid_weight) ./ sd_percent(valid_weight);
        WeightedRSS_SD(i) = sum(weightedResidual.^2, 'omitnan');
    end
end

baseline_idx = find(scenarioNames == "baseline", 1);
RelativeRSS = RSS_fraction2 ./ RSS_fraction2(baseline_idx);
RelativeWeightedRSS_SD = WeightedRSS_SD ./ WeightedRSS_SD(baseline_idx);
% Save summary table

summaryTable = table;
summaryTable.Scenario = scenarioNames;
summaryTable.Group = scenarioGroups;
summaryTable.Label = scenarioLabels;
summaryTable.Description = scenarioDescriptions;

summaryTable.k1 = scenarioKsub(:,1);
summaryTable.k_minus1 = scenarioKsub(:,2);
summaryTable.k2 = scenarioKsub(:,3);
summaryTable.k_minus2 = scenarioKsub(:,4);

summaryTable.k1_to_kminus1 = summaryTable.k1 ./ summaryTable.k_minus1;
summaryTable.k2_to_kminus2 = summaryTable.k2 ./ summaryTable.k_minus2;

summaryTable.k3 = scenarioX(:,1);
summaryTable.k_minus3 = scenarioX(:,2);
summaryTable.k4 = scenarioX(:,3);
summaryTable.k_minus4 = scenarioX(:,4);
summaryTable.k5_reassociation = scenarioX(:,5);
summaryTable.k_minus5_release = scenarioX(:,6);

summaryTable.Final120_percent = Final120_percent;
summaryTable.RSS_fraction2 = RSS_fraction2;
summaryTable.RSS_percent2 = RSS_percent2;
summaryTable.RelativeRSS = RelativeRSS;
summaryTable.WeightedRSS_SD = WeightedRSS_SD;
summaryTable.RelativeWeightedRSS_SD = RelativeWeightedRSS_SD;
summaryTable.RMSE_percent = RMSE_percent;
summaryTable.MaxAbsResidual_percent = MaxAbsResidual_percent;

disp('==== Combined extreme perturbation summary ====');
disp(summaryTable);

writetable(summaryTable, fullfile(output_dir, 'Combined_extreme_perturbation_summary.csv'));
% Save prediction table

prediction_scenario = strings(0,1);
prediction_group = strings(0,1);
prediction_label = strings(0,1);
prediction_time = [];
prediction_exp_mean_percent = [];
prediction_exp_error_percent = [];
prediction_model_percent = [];
prediction_residual_percent = [];

for i = 1:nScenario

    residual_i = modelData_percent(:,i) - mean_percent;

    prediction_scenario = [prediction_scenario; repmat(scenarioNames(i), numel(t_data), 1)]; %#ok<AGROW>
    prediction_group = [prediction_group; repmat(scenarioGroups(i), numel(t_data), 1)]; %#ok<AGROW>
    prediction_label = [prediction_label; repmat(scenarioLabels(i), numel(t_data), 1)]; %#ok<AGROW>
    prediction_time = [prediction_time; t_data]; %#ok<AGROW>
    prediction_exp_mean_percent = [prediction_exp_mean_percent; mean_percent]; %#ok<AGROW>
    prediction_exp_error_percent = [prediction_exp_error_percent; err_percent]; %#ok<AGROW>
    prediction_model_percent = [prediction_model_percent; modelData_percent(:,i)]; %#ok<AGROW>
    prediction_residual_percent = [prediction_residual_percent; residual_i]; %#ok<AGROW>
end

predictionTable = table( ...
    prediction_scenario, prediction_group, prediction_label, prediction_time, ...
    prediction_exp_mean_percent, prediction_exp_error_percent, ...
    prediction_model_percent, prediction_residual_percent, ...
    'VariableNames', {'Scenario','Group','Label','Time_min', ...
    'ExperimentalMean_percent','ExperimentalError_percent', ...
    'Model_percent','Residual_percent'});

writetable(predictionTable, fullfile(output_dir, 'Combined_extreme_perturbation_predictions.csv'));
% One combined trajectory figure

panelWidth  = 7.2;   % inches
panelHeight = 4.2;   % inches

axPos     = [0.11 0.17 0.50 0.75];
legendPos = [0.64 0.16 0.33 0.70];

fig1 = figure( ...
    'Color', 'w', ...
    'Units', 'inches', ...
    'Position', [1 1 panelWidth panelHeight], ...
    'PaperUnits', 'inches', ...
    'PaperPosition', [0 0 panelWidth panelHeight], ...
    'PaperSize', [panelWidth panelHeight], ...
    'InvertHardcopy', 'off');

ax1 = axes( ...
    'Parent', fig1, ...
    'Units', 'normalized', ...
    'Position', axPos);

hold(ax1, 'on');

% Experimental data
errorbar(ax1, t_data, mean_percent, err_percent, 'ko', ...
    'LineWidth', 1.4, ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', 5.5, ...
    'CapSize', 7, ...
    'DisplayName', expLabel);

% Plot all scenarios
for i = 1:nScenario

    if scenarioNames(i) == "baseline"
        lineWidth = 2.8;
    else
        lineWidth = 1.6;
    end

    plot(ax1, t_fine, modelFine_percent(:,i), '-', ...
        'LineWidth', lineWidth, ...
        'DisplayName', scenarioLabels(i));
end

xlabel(ax1, 'Reaction time (min)', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

ylabel(ax1, 'Percentage of Inversion Products', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

set(ax1, ...
    'FontSize', 15, ...
    'FontWeight', 'bold', ...
    'LineWidth', 1.8, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'TickLabelInterpreter', 'tex');

xlim(ax1, [0 120]);
ylim(ax1, [0 105]);
xticks(ax1, 0:20:120);
yticks(ax1, 0:20:100);

grid(ax1, 'off');

lgd1 = legend(ax1, 'Location', 'none');
lgd1.Units = 'normalized';
lgd1.Position = legendPos;
lgd1.FontSize = 10.5;
lgd1.FontWeight = 'bold';
lgd1.Box = 'off';
lgd1.Interpreter = 'tex';
lgd1.ItemTokenSize = [16, 8];

hold(ax1, 'off');

print(fig1, fullfile(output_dir, 'Combined_extreme_perturbation_trajectory.pdf'), ...
    '-dpdf', '-painters');

print(fig1, fullfile(output_dir, 'Combined_extreme_perturbation_trajectory.png'), ...
    '-dpng', '-r600');
% Optional RSS bar plot

fig2 = figure('Color','w', 'Position', [100 100 1100 520]);
hold on;

bar(RelativeRSS, 0.65, ...
    'FaceAlpha', 0.85, ...
    'EdgeColor', 'k', ...
    'LineWidth', 1.2);

yline(1, '--', 'Baseline', 'LineWidth', 1.2);

set(gca, 'YScale', 'log');

xticks(1:nScenario);
xticklabels(scenarioLabels);
xtickangle(35);

ylabel('RSS / baseline RSS', ...
    'FontSize', 16, ...
    'FontWeight', 'bold');

xlabel('Binding/dissociation perturbation', ...
    'FontSize', 16, ...
    'FontWeight', 'bold');

set(gca, ...
    'FontSize', 12.5, ...
    'FontWeight', 'bold', ...
    'LineWidth', 1.4, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'TickLabelInterpreter', 'tex');

grid off;
hold off;

exportgraphics(fig2, fullfile(output_dir, 'Combined_extreme_perturbation_RSS.pdf'), ...
    'ContentType', 'vector');

exportgraphics(fig2, fullfile(output_dir, 'Combined_extreme_perturbation_RSS.png'), ...
    'Resolution', 600);
% Print notes

fprintf('\n============================================================\n');
fprintf('Done. Combined extreme perturbation outputs saved to:\n%s\n', output_dir);
fprintf('============================================================\n');

fprintf('\nImportant interpretation:\n');
fprintf('Only the baseline trajectory was fitted.\n');
fprintf('All other trajectories are parameter-perturbed simulations without refitting.\n');
fprintf('k3, k_{-3}, k4, k_{-4}, k5, and k_{-5} were fixed at baseline best-fit values.\n');
fprintf('Only k1, k_{-1}, k2, and k_{-2} were perturbed.\n');
% Local helper function

function scenarios = addScenario(scenarios, name, group, label, description, ksub_values, x)

    newScenario.Name = string(name);
    newScenario.Group = string(group);
    newScenario.Label = string(label);
    newScenario.Description = string(description);
    newScenario.ksub = ksub_values;
    newScenario.x = x;

    scenarios(end+1) = newScenario;

end
