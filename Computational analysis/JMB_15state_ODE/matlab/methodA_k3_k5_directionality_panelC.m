clear; clc; close all;

global ksub S_tot E_tot

% Figure 4C. Synapsis and product-side directionality perturbations without refitting.

%% ---------- Output folder ----------

output_dir = 'PanelC_directionality_fixedCanvas_outputs';

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% ---------- Global constants ----------

S_tot = 3.16;
E_tot = 102.71;

% Fixed upstream binding and dissociation parameters from Shoura et al. (2012).
ksub = [13, 4, 14, 0.29];

%% ---------- Best-fit baseline parameters ----------

% Keep this consistent with Panel B.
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
% Define Method A perturbation scenarios

scenarios = struct('Name', {}, 'Label', {}, 'Description', {}, 'x', {});

% ---------------- Baseline ----------------
scenarios = addScenario(scenarios, ...
    "baseline", ...
    "Baseline", ...
    "Baseline best-fit parameter set", ...
    x_best);

% ---------------- Substrate-side directional regimes ----------------
% Synapsis favored: k3 increased, k_{-3} decreased
x = x_best;
x(1) = x_best(1) * 10;
x(2) = x_best(2) * 0.1;
scenarios = addScenario(scenarios, ...
    "synapsis_favored", ...
    "k_3 \times 10, k_{-3} \times 0.1", ...
    "Substrate synapsis favored: k3 increased 10-fold and k_-3 reduced 10-fold", ...
    x);

% Unsynapsis favored: k3 decreased, k_{-3} increased
x = x_best;
x(1) = x_best(1) * 0.1;
x(2) = x_best(2) * 10;
scenarios = addScenario(scenarios, ...
    "unsynapsis_favored", ...
    "k_3 \times 0.1, k_{-3} \times 10", ...
    "Substrate unsynapsis favored: k3 reduced 10-fold and k_-3 increased 10-fold", ...
    x);

% ---------------- Product-side directional regimes ----------------
% Product release favored: k5 decreased, k_{-5} increased
x = x_best;
x(5) = x_best(5) * 0.1;
x(6) = x_best(6) * 10;
scenarios = addScenario(scenarios, ...
    "release_favored", ...
    "k_5 \times 0.1, k_{-5} \times 10", ...
    "Product release favored: reassociation reduced and release increased", ...
    x);

% Product-complex retention/reassociation favored: k5 increased, k_{-5} decreased
x = x_best;
x(5) = x_best(5) * 10;
x(6) = x_best(6) * 0.1;
scenarios = addScenario(scenarios, ...
    "reassociation_favored", ...
    "k_5 \times 10, k_{-5} \times 0.1", ...
    "Product-complex retention favored: reassociation increased and release reduced", ...
    x);

% ---------------- Release-suppressed scenarios ----------------
% Product release reduced 10-fold
x = x_best;
x(6) = x_best(6) * 0.1;
scenarios = addScenario(scenarios, ...
    "kminus5_x0p1", ...
    "k_{-5} \times 0.1", ...
    "Product release k_-5 reduced 10-fold", ...
    x);

% Product release nearly eliminated
x = x_best;
x(6) = 1e-6;
scenarios = addScenario(scenarios, ...
    "kminus5_near_zero", ...
    "k_{-5} near zero", ...
    "Product release k_-5 nearly eliminated", ...
    x);

%% ---------- Convert scenarios to arrays ----------

nScenario = numel(scenarios);

scenarioNames = strings(nScenario,1);
scenarioLabels = strings(nScenario,1);
scenarioDescriptions = strings(nScenario,1);
scenarioX = nan(nScenario,6);

for i = 1:nScenario
    scenarioNames(i) = scenarios(i).Name;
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

for i = 1:nScenario

    residual_fraction = modelData_fraction(:,i) - mean_fraction;
    residual_percent  = modelData_percent(:,i) - mean_percent;

    RSS_fraction2(i) = sum(residual_fraction.^2, 'omitnan');
    RSS_percent2(i)  = sum(residual_percent.^2, 'omitnan');

    RMSE_percent(i) = sqrt(mean(residual_percent.^2, 'omitnan'));
    MaxAbsResidual_percent(i) = max(abs(residual_percent), [], 'omitnan');

    valid_weight = isfinite(sd_percent) & sd_percent > 0 & isfinite(residual_percent);

    if any(valid_weight)
        weightedResidual = residual_percent(valid_weight) ./ sd_percent(valid_weight);
        WeightedRSS_SD(i) = sum(weightedResidual.^2, 'omitnan');
    end
end

RelativeRSS = RSS_fraction2 ./ RSS_fraction2(1);
RelativeWeightedRSS_SD = WeightedRSS_SD ./ WeightedRSS_SD(1);
% Save summary table

summaryTable = table;
summaryTable.Scenario = scenarioNames;
summaryTable.Label = scenarioLabels;
summaryTable.Description = scenarioDescriptions;

summaryTable.k3 = scenarioX(:,1);
summaryTable.k_minus3 = scenarioX(:,2);
summaryTable.k4 = scenarioX(:,3);
summaryTable.k_minus4 = scenarioX(:,4);
summaryTable.k5_reassociation = scenarioX(:,5);
summaryTable.k_minus5_release = scenarioX(:,6);

summaryTable.k3_to_k_minus3 = summaryTable.k3 ./ summaryTable.k_minus3;
summaryTable.k_minus3_to_k3 = summaryTable.k_minus3 ./ summaryTable.k3;
summaryTable.k5_to_k_minus5 = summaryTable.k5_reassociation ./ summaryTable.k_minus5_release;
summaryTable.k_minus5_to_k5 = summaryTable.k_minus5_release ./ summaryTable.k5_reassociation;

summaryTable.RSS_fraction2 = RSS_fraction2;
summaryTable.RSS_percent2 = RSS_percent2;
summaryTable.RelativeRSS = RelativeRSS;

summaryTable.WeightedRSS_SD = WeightedRSS_SD;
summaryTable.RelativeWeightedRSS_SD = RelativeWeightedRSS_SD;

summaryTable.RMSE_percent = RMSE_percent;
summaryTable.MaxAbsResidual_percent = MaxAbsResidual_percent;

disp('==== Panel C Method A directionality summary ====');
disp(summaryTable);

writetable(summaryTable, fullfile(output_dir, 'PanelC_MethodA_directionality_summary.csv'));
% Panel C figure: fixed canvas, right-side legend

% ---------- Fixed panel layout ----------
% Use identical values in Panel B to make B/C output the same overall size.
panelWidth  = 7.2;   % inches, total canvas width
panelHeight = 4.2;   % inches, total canvas height

axPos     = [0.11 0.17 0.50 0.75];  % plotting area
legendPos = [0.64 0.20 0.33 0.65];  % right-side legend area

figC = figure( ...
    'Color', 'w', ...
    'Units', 'inches', ...
    'Position', [1 1 panelWidth panelHeight], ...
    'PaperUnits', 'inches', ...
    'PaperPosition', [0 0 panelWidth panelHeight], ...
    'PaperSize', [panelWidth panelHeight], ...
    'InvertHardcopy', 'off');

axC = axes( ...
    'Parent', figC, ...
    'Units', 'normalized', ...
    'Position', axPos);

hold(axC, 'on');

% Experimental data
errorbar(axC, t_data, mean_percent, sem_percent, 'ko', ...
    'LineWidth', 1.4, ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', 5.5, ...
    'CapSize', 7, ...
    'DisplayName', 'Experimental mean \pm SE');

% Model trajectories
for i = 1:nScenario

    if scenarioNames(i) == "baseline"
        lineWidth = 2.8;
    else
        lineWidth = 1.6;
    end

    plot(axC, t_fine, modelFine_percent(:,i), '-', ...
        'LineWidth', lineWidth, ...
        'DisplayName', scenarioLabels(i));
end

% Axis labels
xlabel(axC, 'Reaction time (min)', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

ylabel(axC, 'Percentage of Inversion Products', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

% Axis formatting
set(axC, ...
    'FontSize', 15, ...
    'FontWeight', 'bold', ...
    'LineWidth', 1.8, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'TickLabelInterpreter', 'tex');

xlim(axC, [0 120]);
ylim(axC, [0 105]);

xticks(axC, 0:20:120);
yticks(axC, 0:20:100);

grid(axC, 'off');

% Fixed-position legend
lgdC = legend(axC, 'Location', 'none');
lgdC.Units = 'normalized';
lgdC.Position = legendPos;
lgdC.FontSize = 11;
lgdC.FontWeight = 'bold';
lgdC.Box = 'off';
lgdC.Interpreter = 'tex';
lgdC.ItemTokenSize = [16, 8];

hold(axC, 'off');

%% ---------- Export with fixed canvas ----------
% print() is used instead of exportgraphics() to avoid automatic cropping
% that can make Panel B and Panel C appear different in size.

print(figC, fullfile(output_dir, 'PanelC_directionality_trajectory_fixedCanvas.pdf'), ...
    '-dpdf', '-painters');

print(figC, fullfile(output_dir, 'PanelC_directionality_trajectory_fixedCanvas.png'), ...
    '-dpng', '-r600');
% Print notes

fprintf('\n============================================================\n');
fprintf('Done. Panel C outputs saved to:\n%s\n', output_dir);
fprintf('============================================================\n');

fprintf('\nImportant interpretation:\n');
fprintf('Only the baseline curve is fitted.\n');
fprintf('All other curves are parameter-perturbed simulations without refitting.\n');
% Local helper function

function scenarios = addScenario(scenarios, name, label, description, x)

    newScenario.Name = string(name);
    newScenario.Label = string(label);
    newScenario.Description = string(description);
    newScenario.x = x;

    scenarios(end+1) = newScenario;

end
