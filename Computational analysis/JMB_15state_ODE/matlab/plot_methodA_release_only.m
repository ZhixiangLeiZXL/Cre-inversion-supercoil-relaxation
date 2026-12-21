clear; clc; close all;

global ksub S_tot E_tot

% Figure 4B. Product-release perturbations from the saved baseline without refitting.
% The local solver preserves the original nonnegative-state option.

%% ---------- Output folder ----------

output_dir = 'PanelB_release_fixedCanvas_outputs';

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% ---------- Global constants ----------

S_tot = 3.16;
E_tot = 102.71;
ksub = [13 4 14 0.29];

%% ---------- Best-fit baseline parameters ----------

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

expMean_percent = mean(replicate_percentages, 2);
expSD_percent   = std(replicate_percentages, 0, 2);
expSEM_percent  = expSD_percent ./ sqrt(size(replicate_percentages, 2));
% Define release-focused Method A perturbation scenarios

scenarioNames = strings(0,1);
scenarioLabels = strings(0,1);
scenarioDescriptions = strings(0,1);
scenarioX = [];

% 1. Baseline
scenarioNames(end+1,1) = "baseline";
scenarioLabels(end+1,1) = "Baseline";
scenarioDescriptions(end+1,1) = "Baseline best-fit parameter set";
scenarioX(end+1,:) = x_best;

% 2. Release reduced 2-fold
x = x_best;
x(6) = x_best(6) * 0.5;
scenarioNames(end+1,1) = "release_x0p5";
scenarioLabels(end+1,1) = "k_{-5} \times 0.5";
scenarioDescriptions(end+1,1) = "Product release k_-5 reduced 2-fold";
scenarioX(end+1,:) = x;

% 3. Release reduced 10-fold
x = x_best;
x(6) = x_best(6) * 0.1;
scenarioNames(end+1,1) = "release_x0p1";
scenarioLabels(end+1,1) = "k_{-5} \times 0.1";
scenarioDescriptions(end+1,1) = "Product release k_-5 reduced 10-fold";
scenarioX(end+1,:) = x;

% 4. Release reduced 100-fold
x = x_best;
x(6) = x_best(6) * 0.01;
scenarioNames(end+1,1) = "release_x0p01";
scenarioLabels(end+1,1) = "k_{-5} \times 0.01";
scenarioDescriptions(end+1,1) = "Product release k_-5 reduced 100-fold";
scenarioX(end+1,:) = x;

% 5. Release near zero
x = x_best;
x(6) = 1e-6;
scenarioNames(end+1,1) = "release_near_zero";
scenarioLabels(end+1,1) = "k_{-5} near zero";
scenarioDescriptions(end+1,1) = "Product release k_-5 nearly eliminated";
scenarioX(end+1,:) = x;

% 6. Release increased 10-fold
x = x_best;
x(6) = x_best(6) * 10;
scenarioNames(end+1,1) = "release_x10";
scenarioLabels(end+1,1) = "k_{-5} \times 10";
scenarioDescriptions(end+1,1) = "Product release k_-5 increased 10-fold";
scenarioX(end+1,:) = x;

% 7. Product-complex retention favored:
% increase reassociation and reduce release.
x = x_best;
x(5) = x_best(5) * 10;    % k5: PE4 -> PSC, reassociation
x(6) = x_best(6) * 0.1;   % k_-5: PSC -> PE4, release
scenarioNames(end+1,1) = "k5x10_kminus5x0p1";
scenarioLabels(end+1,1) = "k_5 \times 10, k_{-5} \times 0.1";
scenarioDescriptions(end+1,1) = "Product-complex retention favored: k5 increased 10-fold and k_-5 reduced 10-fold";
scenarioX(end+1,:) = x;

nScenario = numel(scenarioNames);
% Simulate all release-focused scenarios

modelFine_percent = nan(length(t_fine), nScenario);
modelData_percent = nan(length(t_data), nScenario);

for i = 1:nScenario

    x = scenarioX(i,:);

    [~, Yfine] = simulate_with_output(x, t_fine);
    [~, Ydata] = simulate_with_output(x, t_data);

    modelFine_percent(:,i) = observed_product_percent(Yfine, S_tot);
    modelData_percent(:,i) = observed_product_percent(Ydata, S_tot);
end
% Calculate RSS table

RSS_percent2 = nan(nScenario,1);
RSS_fraction2 = nan(nScenario,1);
relativeRSS = nan(nScenario,1);

weightedRSS_SD = nan(nScenario,1);
relativeWeightedRSS_SD = nan(nScenario,1);

RMSE_percent = nan(nScenario,1);
maxAbsResidual_percent = nan(nScenario,1);

for i = 1:nScenario

    residual_percent = modelData_percent(:,i) - expMean_percent;

    RSS_percent2(i) = sum(residual_percent.^2, 'omitnan');
    RSS_fraction2(i) = RSS_percent2(i) / 10000;

    RMSE_percent(i) = sqrt(mean(residual_percent.^2, 'omitnan'));
    maxAbsResidual_percent(i) = max(abs(residual_percent), [], 'omitnan');

    valid_weight = isfinite(expSD_percent) & expSD_percent > 0 & isfinite(residual_percent);

    if any(valid_weight)
        weightedResidual = residual_percent(valid_weight) ./ expSD_percent(valid_weight);
        weightedRSS_SD(i) = sum(weightedResidual.^2, 'omitnan');
    end
end

relativeRSS = RSS_percent2 ./ RSS_percent2(1);
relativeWeightedRSS_SD = weightedRSS_SD ./ weightedRSS_SD(1);

%% ---------- Save summary table ----------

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

summaryTable.k5_to_k_minus5 = summaryTable.k5_reassociation ./ summaryTable.k_minus5_release;
summaryTable.k_minus5_to_k5 = summaryTable.k_minus5_release ./ summaryTable.k5_reassociation;

summaryTable.RSS_percent2 = RSS_percent2;
summaryTable.RSS_fraction2 = RSS_fraction2;
summaryTable.RelativeRSS = relativeRSS;

summaryTable.WeightedRSS_SD = weightedRSS_SD;
summaryTable.RelativeWeightedRSS_SD = relativeWeightedRSS_SD;

summaryTable.RMSE_percent = RMSE_percent;
summaryTable.MaxAbsResidual_percent = maxAbsResidual_percent;

disp('==== Panel B Method A release-focused summary ====');
disp(summaryTable);

writetable(summaryTable, fullfile(output_dir, 'PanelB_MethodA_release_summary.csv'));
% Panel B figure: fixed canvas, right-side legend

% ---------- Fixed panel layout ----------
% Use identical values in Panel C to make B/C output the same overall size.
panelWidth  = 7.2;   % inches, total canvas width
panelHeight = 4.2;   % inches, total canvas height

axPos     = [0.11 0.17 0.50 0.75];  % plotting area
legendPos = [0.64 0.20 0.33 0.65];  % right-side legend area

figB = figure( ...
    'Color', 'w', ...
    'Units', 'inches', ...
    'Position', [1 1 panelWidth panelHeight], ...
    'PaperUnits', 'inches', ...
    'PaperPosition', [0 0 panelWidth panelHeight], ...
    'PaperSize', [panelWidth panelHeight], ...
    'InvertHardcopy', 'off');

axB = axes( ...
    'Parent', figB, ...
    'Units', 'normalized', ...
    'Position', axPos);

hold(axB, 'on');

% Experimental data
errorbar(axB, t_data, expMean_percent, expSEM_percent, 'ko', ...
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

    plot(axB, t_fine, modelFine_percent(:,i), '-', ...
        'LineWidth', lineWidth, ...
        'DisplayName', scenarioLabels(i));
end

% Axis labels
xlabel(axB, 'Reaction time (min)', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

ylabel(axB, 'Percentage of Inversion Products', ...
    'FontSize', 18, ...
    'FontWeight', 'bold');

% Axis formatting
set(axB, ...
    'FontSize', 15, ...
    'FontWeight', 'bold', ...
    'LineWidth', 1.8, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'TickLabelInterpreter', 'tex');

xlim(axB, [0 120]);
ylim(axB, [0 105]);

xticks(axB, 0:20:120);
yticks(axB, 0:20:100);

grid(axB, 'off');

% Fixed-position legend
lgdB = legend(axB, 'Location', 'none');
lgdB.Units = 'normalized';
lgdB.Position = legendPos;
lgdB.FontSize = 11;
lgdB.FontWeight = 'bold';
lgdB.Box = 'off';
lgdB.Interpreter = 'tex';
lgdB.ItemTokenSize = [16, 8];

hold(axB, 'off');

%% ---------- Export with fixed canvas ----------
% print() is used instead of exportgraphics() to avoid automatic cropping
% that can make Panel B and Panel C appear different in size.

print(figB, fullfile(output_dir, 'PanelB_release_trajectory_fixedCanvas.pdf'), ...
    '-dpdf', '-painters');

print(figB, fullfile(output_dir, 'PanelB_release_trajectory_fixedCanvas.png'), ...
    '-dpng', '-r600');
% Print notes

fprintf('\n============================================================\n');
fprintf('Done. Panel B outputs saved to:\n%s\n', output_dir);
fprintf('============================================================\n');

fprintf('\nImportant interpretation:\n');
fprintf('Only the baseline curve is fitted.\n');
fprintf('All other curves are parameter-perturbed simulations without refitting.\n');
% Local functions

function product_percent = observed_product_percent(Y, S_tot)
    % Observed product includes PSC and downstream product states.
    % y(9:15) = PSC + PE4 + PE3 + PE2a + PE2b + PE + P
    product_percent = sum(Y(:,9:15), 2) ./ S_tot * 100;
end

function [t_out, Y_out] = simulate_with_output(x, t_query)

    global S_tot E_tot

    y0 = [S_tot; E_tot; zeros(13,1)];

    tspan = [0, max(t_query)];

    options = odeset( ...
        'RelTol', 1e-6, ...
        'AbsTol', 1e-8, ...
        'NonNegative', 1:15);

    try
        sol = ode15s(@(t,y) f(t,y,x), tspan, y0, options);
        t_out = t_query;
        Y_out = deval(sol, t_query)';
    catch ME
        warning('ODE failed. x = %s. Error: %s', mat2str(x), ME.message);
        t_out = t_query;
        Y_out = nan(length(t_query), 15);
    end
end
