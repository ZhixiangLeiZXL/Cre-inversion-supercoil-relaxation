clear; clc; close all;

global ksub S_tot E_tot

% Supplementary Figure 7A-B. Equal-rate and fixed-sum k4/k_4 perturbations without refitting.

%% ---------- Output folder ----------

output_dir = 'MethodA_k4_ratio_perturbation_outputs';

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% ---------- Global constants ----------

S_tot = 3.16;
E_tot = 102.71;

ksub = [13, 4, 14, 0.29];

%% ---------- Best-fit baseline parameters ----------

% Saved baseline parameters for the Supplementary Figure 7A–B simulations.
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

% Choose error bar type for trajectory figures: "SEM" or "SD"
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
% Define Method A perturbation scenarios

scenarios = struct('Name', {}, 'Group', {}, 'Label', {}, 'Description', {}, 'x', {});

%% ---------- Group 1: Equal-rate magnitude sensitivity ----------

equal_values = [1, 3, 10, 30, 100];

for v = equal_values

    x = x_best;
    x(3) = v;   % k4
    x(4) = v;   % k_{-4}

    if v == 10
        labelText = "Baseline";
        nameText = "equal_10_baseline";
        descText = "Equal-rate baseline: k4 = k_{-4} = 10";
    else
        labelText = sprintf('k_4 = k_{-4} = %g', v);
        nameText = sprintf('equal_%g', v);
        descText = sprintf('Equal-rate magnitude perturbation: k4 = k_{-4} = %g', v);
    end

    scenarios = addScenario(scenarios, ...
        string(nameText), ...
        "equal_rate_magnitude", ...
        string(labelText), ...
        string(descText), ...
        x);
end

%% ---------- Group 2: Ratio sensitivity at fixed total magnitude ----------
%
% Here total k4 + k_{-4} is fixed at 200.

total_k4_sum = 200;
ratio_values = [0.01, 0.1, 1, 10, 100];   % ratio = k_{-4}/k4

for r = ratio_values

    k4_value = total_k4_sum / (1 + r);
    kminus4_value = total_k4_sum * r / (1 + r);

    x = x_best;
    x(3) = k4_value;
    x(4) = kminus4_value;

    labelText = sprintf('k_{-4}/k_4 = %g', r);
    nameText = sprintf('ratio_%g_sum200', r);
    descText = sprintf('Ratio perturbation at fixed k4 + k_{-4} = 200; k_{-4}/k4 = %g', r);

    scenarios = addScenario(scenarios, ...
        string(nameText), ...
        "ratio_sensitivity_sum200", ...
        string(labelText), ...
        string(descText), ...
        x);
end

%% ---------- Convert scenarios to arrays ----------

nScenario = numel(scenarios);

scenarioNames = strings(nScenario,1);
scenarioGroups = strings(nScenario,1);
scenarioLabels = strings(nScenario,1);
scenarioDescriptions = strings(nScenario,1);
scenarioX = nan(nScenario,6);

for i = 1:nScenario
    scenarioNames(i) = scenarios(i).Name;
    scenarioGroups(i) = scenarios(i).Group;
    scenarioLabels(i) = scenarios(i).Label;
    scenarioDescriptions(i) = scenarios(i).Description;
    scenarioX(i,:) = scenarios(i).x;
end
% Simulate all Method A scenarios

modelData_fraction = nan(numel(t_data), nScenario);
modelData_percent  = nan(numel(t_data), nScenario);

modelFine_fraction = nan(numel(t_fine), nScenario);
modelFine_percent  = nan(numel(t_fine), nScenario);

for i = 1:nScenario

    x = scenarioX(i,:);

    modelData_fraction(:,i) = inversion_fitfun(x, t_data);
    modelFine_fraction(:,i) = inversion_fitfun(x, t_fine);

    modelData_percent(:,i) = modelData_fraction(:,i) * 100;
    modelFine_percent(:,i) = modelFine_fraction(:,i) * 100;
end
% Calculate RSS and residual metrics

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

% Baseline is k4 = k_{-4} = 10, i.e. equal_10_baseline.
baseline_idx = find(scenarioNames == "equal_10_baseline", 1);

if isempty(baseline_idx)
    error('Baseline scenario equal_10_baseline not found.');
end

RelativeRSS = RSS_fraction2 ./ RSS_fraction2(baseline_idx);
RelativeWeightedRSS_SD = WeightedRSS_SD ./ WeightedRSS_SD(baseline_idx);
% Save summary table

summaryTable = table;
summaryTable.Scenario = scenarioNames;
summaryTable.Group = scenarioGroups;
summaryTable.Label = scenarioLabels;
summaryTable.Description = scenarioDescriptions;

summaryTable.k3 = scenarioX(:,1);
summaryTable.k_minus3 = scenarioX(:,2);
summaryTable.k4 = scenarioX(:,3);
summaryTable.k_minus4 = scenarioX(:,4);
summaryTable.k5_reassociation = scenarioX(:,5);
summaryTable.k_minus5_release = scenarioX(:,6);

summaryTable.k_minus4_to_k4 = summaryTable.k_minus4 ./ summaryTable.k4;
summaryTable.k4_plus_k_minus4 = summaryTable.k4 + summaryTable.k_minus4;

summaryTable.Final120_percent = Final120_percent;

summaryTable.RSS_fraction2 = RSS_fraction2;
summaryTable.RSS_percent2 = RSS_percent2;
summaryTable.RelativeRSS = RelativeRSS;

summaryTable.WeightedRSS_SD = WeightedRSS_SD;
summaryTable.RelativeWeightedRSS_SD = RelativeWeightedRSS_SD;

summaryTable.RMSE_percent = RMSE_percent;
summaryTable.MaxAbsResidual_percent = MaxAbsResidual_percent;

disp('==== Method A k4/k_{-4} perturbation summary ====');
disp(summaryTable);

writetable(summaryTable, fullfile(output_dir, 'MethodA_k4_kminus4_perturbation_summary.csv'));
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

writetable(predictionTable, fullfile(output_dir, 'MethodA_k4_kminus4_predictions.csv'));
% Figure 1: Equal-rate magnitude sensitivity trajectories

group1_idx = find(scenarioGroups == "equal_rate_magnitude");

fig1 = figure('Color','w', 'Position', [100 100 950 600]);
hold on;

errorbar(t_data, mean_percent, err_percent, 'ko', ...
    'LineWidth', 1.4, ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', 6, ...
    'CapSize', 8, ...
    'DisplayName', expLabel);

for j = 1:numel(group1_idx)

    i = group1_idx(j);

    if scenarioNames(i) == "equal_10_baseline"
        lineWidth = 3.0;
    else
        lineWidth = 1.8;
    end

    plot(t_fine, modelFine_percent(:,i), '-', ...
        'LineWidth', lineWidth, ...
        'DisplayName', scenarioLabels(i));
end

xlabel('Reaction time (min)', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

ylabel('Percentage of Inversion Products', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

xlim([0 120]);
ylim([0 105]);
xticks(0:20:120);
yticks(0:20:100);

set(gca, ...
    'FontSize', 15, ...
    'FontWeight', 'bold', ...
    'LineWidth', 1.6, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'TickLabelInterpreter', 'tex');

lgd1 = legend('Location', 'eastoutside');
lgd1.FontSize = 11;
lgd1.FontWeight = 'bold';
lgd1.Box = 'off';
lgd1.Interpreter = 'tex';

grid off;
hold off;

exportgraphics(fig1, fullfile(output_dir, 'MethodA_equal_rate_magnitude_trajectories.pdf'), ...
    'ContentType', 'vector');

exportgraphics(fig1, fullfile(output_dir, 'MethodA_equal_rate_magnitude_trajectories.png'), ...
    'Resolution', 600);
% Figure 2: Ratio sensitivity trajectories at fixed k4 + k_{-4} = 200

group2_idx = find(scenarioGroups == "ratio_sensitivity_sum200");

fig2 = figure('Color','w', 'Position', [100 100 950 600]);
hold on;

errorbar(t_data, mean_percent, err_percent, 'ko', ...
    'LineWidth', 1.4, ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', 6, ...
    'CapSize', 8, ...
    'DisplayName', expLabel);

% Also plot baseline fitted trajectory as reference
plot(t_fine, modelFine_percent(:,baseline_idx), '-', ...
    'LineWidth', 3.0, ...
    'DisplayName', 'Baseline');

for j = 1:numel(group2_idx)

    i = group2_idx(j);

    plot(t_fine, modelFine_percent(:,i), '-', ...
        'LineWidth', 1.8, ...
        'DisplayName', scenarioLabels(i));
end

xlabel('Reaction time (min)', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

ylabel('Percentage of Inversion Products', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

xlim([0 120]);
ylim([0 105]);
xticks(0:20:120);
yticks(0:20:100);

set(gca, ...
    'FontSize', 15, ...
    'FontWeight', 'bold', ...
    'LineWidth', 1.6, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'TickLabelInterpreter', 'tex');

lgd2 = legend('Location', 'eastoutside');
lgd2.FontSize = 11;
lgd2.FontWeight = 'bold';
lgd2.Box = 'off';
lgd2.Interpreter = 'tex';

grid off;
hold off;

exportgraphics(fig2, fullfile(output_dir, 'MethodA_ratio_sensitivity_sum200_trajectories.pdf'), ...
    'ContentType', 'vector');

exportgraphics(fig2, fullfile(output_dir, 'MethodA_ratio_sensitivity_sum200_trajectories.png'), ...
    'Resolution', 600);
% Figure 3: RSS summary bar plot

fig3 = figure('Color','w', 'Position', [100 100 1100 550]);
hold on;

bar(RelativeRSS, 0.65, ...
    'FaceAlpha', 0.85, ...
    'EdgeColor', 'k', ...
    'LineWidth', 1.2);

yline(1, '--', 'Baseline', 'LineWidth', 1.2);
yline(2, ':', '2x', 'LineWidth', 1.0);
yline(10, ':', '10x', 'LineWidth', 1.0);

set(gca, 'YScale', 'log');

xticks(1:nScenario);
xticklabels(scenarioLabels);
xtickangle(45);

ylabel('RSS / baseline RSS', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

xlabel('k_4 / k_{-4} perturbation', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

set(gca, ...
    'FontSize', 13, ...
    'FontWeight', 'bold', ...
    'LineWidth', 1.5, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'TickLabelInterpreter', 'tex');

grid off;

yMax = max(RelativeRSS, [], 'omitnan');
ylim([0.8, yMax * 2]);

hold off;

exportgraphics(fig3, fullfile(output_dir, 'MethodA_k4_kminus4_RSS_summary.pdf'), ...
    'ContentType', 'vector');

exportgraphics(fig3, fullfile(output_dir, 'MethodA_k4_kminus4_RSS_summary.png'), ...
    'Resolution', 600);
% Print notes

fprintf('\n============================================================\n');
fprintf('Done. Method A k4/k_{-4} perturbation outputs saved to:\n%s\n', output_dir);
fprintf('============================================================\n');

fprintf('\nImportant interpretation:\n');
fprintf('Only the baseline trajectory was fitted.\n');
fprintf('All other trajectories are parameter-perturbed simulations without refitting.\n');
fprintf('k3, k_{-3}, k5, and k_{-5} were fixed at their baseline best-fit values.\n');
fprintf('Only k4 and k_{-4} were perturbed.\n');
% Local helper function

function scenarios = addScenario(scenarios, name, group, label, description, x)

    newScenario.Name = string(name);
    newScenario.Group = string(group);
    newScenario.Label = string(label);
    newScenario.Description = string(description);
    newScenario.x = x;

    scenarios(end+1) = newScenario;

end
