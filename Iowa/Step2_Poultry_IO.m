clc; clear; close all;
format long
warning('off', 'all')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Configuration parameters
noise_level_incidence_zero = 0.1;
noise_level_incidence_nonzero = 0.2;
noise_level_cumulative = 0.1;
delta_l_min = 1/12;
delta_l_max = 1/6;
delta_n_min = 1/3;
delta_n_max = 1;
phi_range = [30/7, 30/2];   % phi ~ U(30/7, 30/2) (2-7 day delay in detection)
NumCurves = 100;

% [alpha_ll; alpha_nl; alpha_ln; alpha_nn]
alpha0 = [0.25; 0.005; 5; 2];
haar_j = 5;

lb_beta = 0;
ub_beta = Inf;
lb_alpha = [1e-3; 1e-3; 1e-3; 1e-3];
ub_alpha = [Inf; Inf; Inf; Inf];

A1 = 971420000;
A2 = 640448700;
N_w = (A1+A2)/2;
Np = [68; 5722];  % [N_l; N_n]

options = optimoptions('lsqnonlin', ...
'Algorithm', 'levenberg-marquardt', ...
'Display', 'iter', ...
'MaxIterations', 30, ...
'FunctionTolerance', 1e-15, ...
'StepTolerance', 1e-15, ...
'UseParallel', true);

results_dir = 'Results_Poultry_IO';
mkdir(results_dir);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load observation data
Data = readtable('poultry_summary_by_flocktype.xlsx');
Data_nonlayer_incidence = Data{:,2};
Data_layer_incidence = Data{:,3};

tdata = (1:height(Data))';
Data_layer_cumulative = cumsum(Data_layer_incidence);
Data_nonlayer_cumulative = cumsum(Data_nonlayer_incidence);

a = min(tdata);
b = max(tdata);
ndata = length(tdata);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load wild-bird I_w bundle
Iw_table = readtable(fullfile('Results_Wildbird_IO', 'I_w_IO.xlsx'));
mean_I_w = mean(Iw_table{:, 2:end}, 2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Normalization and noisy data generation
mean_layer_incidence = mean(abs(Data_layer_incidence(Data_layer_incidence > 0)));
mean_nonlayer_incidence = mean(abs(Data_nonlayer_incidence(Data_nonlayer_incidence > 0)));
mean_layer_cumulative = mean(abs(Data_layer_cumulative(Data_layer_cumulative > 0)));
mean_nonlayer_cumulative = mean(abs(Data_nonlayer_cumulative(Data_nonlayer_cumulative > 0)));

noise_layer_incidence = noise_level_incidence_zero * mean_layer_incidence * ones(ndata, 1);
noise_layer_incidence(Data_layer_incidence > 0) = noise_level_incidence_nonzero * mean_layer_incidence;
noise_n_incidence = noise_level_incidence_zero * mean_nonlayer_incidence * ones(ndata, 1);
noise_n_incidence(Data_nonlayer_incidence > 0) = noise_level_incidence_nonzero * mean_nonlayer_incidence;
noise_layer_cumulative = noise_level_cumulative * mean_layer_cumulative;
noise_n_cumulative = noise_level_cumulative * mean_nonlayer_cumulative;

weight_incidence_l = 214000 / mean_layer_incidence;
weight_cumulative_l = 11500 / mean_layer_cumulative;
weight_incidence_n = 19000 / mean_nonlayer_incidence;
weight_cumulative_n = 80000 / mean_nonlayer_cumulative;

I0_p = [5; 7];
S0_p = Np - I0_p;
X0 = [S0_p; I0_p; zeros(2,1)];  % [S_l; S_n; I_l; I_n; C_l; C_n]

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Haar beta setup
haar_L = ndata;

m_beta_l = 2^haar_j;
m_beta_n = 2^haar_j;
m_beta_total = m_beta_l + m_beta_n;

beta_l_initial_constant = 40;
beta_n_initial_constant = 650;

beta_l_0 = [(beta_l_initial_constant / m_beta_l) * ones(m_beta_l-5, 1); zeros(5, 1)];
beta_n_0 = (beta_n_initial_constant / m_beta_n) * ones(m_beta_n, 1);

theta0 = [beta_l_0; beta_n_0; alpha0];
lb = [lb_beta*ones(m_beta_total, 1); lb_alpha];
ub = [ub_beta*ones(m_beta_total, 1); ub_alpha];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Generate noisy observation curves
curves_layer_incidence = zeros(ndata, NumCurves);
curves_n_incidence = zeros(ndata, NumCurves);
curves_layer_cumulative = zeros(ndata, NumCurves);
curves_n_cumulative = zeros(ndata, NumCurves);

rng(0);
for i = 1:NumCurves
noisy_layer_incidence = Data_layer_incidence + normrnd(zeros(ndata, 1), noise_layer_incidence);
noisy_layer_incidence(noisy_layer_incidence < 0) = 0;
noisy_layer_cumulative = Data_layer_cumulative + normrnd(0, noise_layer_cumulative, ndata, 1);
noisy_layer_cumulative(noisy_layer_cumulative < 0) = 0;
curves_layer_incidence(:, i) = noisy_layer_incidence;
curves_layer_cumulative(:, i) = noisy_layer_cumulative;

noisy_n_incidence = Data_nonlayer_incidence + normrnd(zeros(ndata, 1), noise_n_incidence);
noisy_n_incidence(noisy_n_incidence < 0) = 0;
noisy_n_cumulative = Data_nonlayer_cumulative + normrnd(0, noise_n_cumulative, ndata, 1);
noisy_n_cumulative(noisy_n_cumulative < 0) = 0;
curves_n_incidence(:, i) = noisy_n_incidence;
curves_n_cumulative(:, i) = noisy_n_cumulative;
end

ExpData = [curves_layer_incidence*weight_incidence_l; curves_layer_cumulative*weight_cumulative_l; ...
curves_n_incidence*weight_incidence_n; curves_n_cumulative*weight_cumulative_n];

Delta_params = zeros(NumCurves, 2);
rng(0);
for i = 1:NumCurves
Delta_params(i, 1) = delta_l_min + (delta_l_max - delta_l_min) * rand();
Delta_params(i, 2) = delta_n_min + (delta_n_max - delta_n_min) * rand();
end
rng(6001);
Phi_params = phi_range(1) + (phi_range(2) - phi_range(1)) * rand(NumCurves, 1);   % phi for each bootstrap curve

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN
Beta_params = zeros(NumCurves, m_beta_total);
Alpha_params = zeros(NumCurves, 4);
curves_results_layer_inc = zeros(NumCurves, ndata);
curves_results_n_inc = zeros(NumCurves, ndata);
curves_results_layer_cum = zeros(NumCurves, ndata);
curves_results_n_cum = zeros(NumCurves, ndata);

parfor i = 1:NumCurves
ObsData_p = ExpData(:,i);
delta_vec = Delta_params(i, :)';
phi_i = Phi_params(i);

theta_opt_i = lsqnonlin(@(theta) Phi_poultry(theta, tdata, X0, m_beta_l, m_beta_n, ...
phi_i, delta_vec, Np, a, haar_L, weight_incidence_l, weight_cumulative_l, ...
weight_incidence_n, weight_cumulative_n, N_w, mean_I_w, tdata) - ObsData_p, ...
theta0, lb, ub, options);

Beta_params(i,:) = theta_opt_i(1:m_beta_total)';
Alpha_params(i,:) = theta_opt_i(m_beta_total+1:m_beta_total+4)';

q_all = I_poultry(theta_opt_i, tdata, X0, m_beta_l, m_beta_n, phi_i, delta_vec, Np, a, haar_L, N_w, mean_I_w, tdata);
curves_results_layer_inc(i,:) = q_all(1:ndata)';
curves_results_layer_cum(i,:) = q_all(ndata+1:2*ndata)';
curves_results_n_inc(i,:) = q_all(2*ndata+1:3*ndata)';
curves_results_n_cum(i,:) = q_all(3*ndata+1:end)';
fprintf('Curve %d completed successfully.\n', i);
end

beta_params_opt_flat = mean(Beta_params, 1)';
beta_l_params_opt = beta_params_opt_flat(1:m_beta_l);
beta_n_params_opt = beta_params_opt_flat(m_beta_l+1:m_beta_total);

save(fullfile(results_dir, 'poultry_results_IO.mat'), 'Alpha_params', 'Beta_params', 'Delta_params', 'Phi_params', ...
'Np', 'N_w', 'a', 'b', 'haar_L', 'm_beta_l', 'm_beta_n');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot formatting
start_date = datetime(2022, 3, 1);
tdata_plot = start_date + calmonths(tdata - 1);
t_start = tdata_plot(1);
t_end = tdata_plot(end);
t_mid = t_start + (t_end - t_start)/2;

noisy_color = [0, 1, 1];
rec_color_l = [0.30, 0.75, 0.30];
rec_color_n = [0.60, 0.40, 0.80];
mean_color = [1, 0, 0];
font_date = 16;
font_legend = 12;
initial_guess_color = [0.55 0.27 0.07];
poultry_panel_size = [1 1 8.8 5.4];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Cumulative poultry fit
figure1 = figure('Units', 'inches', 'Position', poultry_panel_size);

subplot(1, 2, 1);
h1 = plot(tdata_plot, curves_layer_cumulative, 'Color', [noisy_color 0.3], 'LineWidth', 1);
hold on;
h2 = plot(tdata_plot, curves_results_layer_cum', 'Color', [rec_color_l 0.3], 'LineWidth', 1);
h3 = plot(tdata_plot, mean(curves_results_layer_cum, 1), '-', 'Color', mean_color, 'LineWidth', 2);
pi_lo_lc = plot(tdata_plot, prctile(curves_results_layer_cum, 2.5, 1), 'k--', 'LineWidth', 1.5);
plot(tdata_plot, prctile(curves_results_layer_cum, 97.5, 1), 'k--', 'LineWidth', 1.5);
h4 = plot(tdata_plot, Data_layer_cumulative, 'ko', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
ylabel('Cumulative Cases', 'Interpreter', 'latex', 'FontSize', 20);
title('Layer Farms', 'Interpreter', 'latex', 'FontSize', 18);
ylim([3 22]);
legend([h1(1) h2(1) h4 h3 pi_lo_lc], {'Noisy Data', 'Reconstructed Curves', 'Reported Data', 'Mean', '95\%PI'}, ...
'Interpreter', 'latex', 'Location', 'northwest', 'Color', 'none', 'FontSize', font_legend);
set(gca, 'FontSize', 17, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
pbaspect([1 1 1]);
date_axis(gca, t_start, t_mid, t_end, font_date);

subplot(1, 2, 2);
h1 = plot(tdata_plot, curves_n_cumulative, 'Color', [noisy_color 0.3], 'LineWidth', 1);
hold on;
h2 = plot(tdata_plot, curves_results_n_cum', 'Color', [rec_color_n 0.3], 'LineWidth', 1);
h3 = plot(tdata_plot, mean(curves_results_n_cum, 1), '-', 'Color', mean_color, 'LineWidth', 2);
pi_lo_nc = plot(tdata_plot, prctile(curves_results_n_cum, 2.5, 1), 'k--', 'LineWidth', 1.5);
plot(tdata_plot, prctile(curves_results_n_cum, 97.5, 1), 'k--', 'LineWidth', 1.5);
h4 = plot(tdata_plot, Data_nonlayer_cumulative, 'ko', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
title('Non-layer Farms', 'Interpreter', 'latex', 'FontSize', 18);
ylim([0 65]);
legend([h1(1) h2(1) h4 h3 pi_lo_nc], {'Noisy Data', 'Reconstructed Curves', 'Reported Data', 'Mean', '95\%PI'}, ...
'Interpreter', 'latex', 'Location', 'northwest', 'Color', 'none', 'FontSize', font_legend);
set(gca, 'FontSize', 17, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
pbaspect([1 1 1]);
date_axis(gca, t_start, t_mid, t_end, font_date);

saveFigurePDF(figure1, fullfile(results_dir, 'poultry_cumulative_fit_nocontrol_IO.pdf'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Incidence poultry fit
figure2 = figure('Units', 'inches', 'Position', poultry_panel_size);

subplot(1, 2, 1);
h1 = plot(tdata_plot, curves_layer_incidence, 'Color', [noisy_color 0.3], 'LineWidth', 1);
hold on;
h2 = plot(tdata_plot, curves_results_layer_inc', 'Color', [rec_color_l 0.3], 'LineWidth', 1);
h3 = plot(tdata_plot, mean(curves_results_layer_inc, 1), '-', 'Color', mean_color, 'LineWidth', 2);
pi_lo_li = plot(tdata_plot, prctile(curves_results_layer_inc, 2.5, 1), 'k--', 'LineWidth', 1.5);
plot(tdata_plot, prctile(curves_results_layer_inc, 97.5, 1), 'k--', 'LineWidth', 1.5);
h4 = plot(tdata_plot, Data_layer_incidence, 'ko', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
ylabel('Incidence Cases', 'Interpreter', 'latex', 'FontSize', 20);
title('Layer Farms', 'Interpreter', 'latex', 'FontSize', 18);
legend([h1(1) h2(1) h4 h3 pi_lo_li], {'Noisy Data', 'Reconstructed Curves', 'Reported Data', 'Mean', '95\%PI'}, ...
'Interpreter', 'latex', 'Location', 'northwest', 'Color', 'none', 'FontSize', font_legend);
set(gca, 'FontSize', 17, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
pbaspect([1 1 1]);
date_axis(gca, t_start, t_mid, t_end, font_date);

subplot(1, 2, 2);
h1 = plot(tdata_plot, curves_n_incidence, 'Color', [noisy_color 0.3], 'LineWidth', 1);
hold on;
h2 = plot(tdata_plot, curves_results_n_inc', 'Color', [rec_color_n 0.3], 'LineWidth', 1);
h3 = plot(tdata_plot, mean(curves_results_n_inc, 1), '-', 'Color', mean_color, 'LineWidth', 2);
pi_lo_ni = plot(tdata_plot, prctile(curves_results_n_inc, 2.5, 1), 'k--', 'LineWidth', 1.5);
plot(tdata_plot, prctile(curves_results_n_inc, 97.5, 1), 'k--', 'LineWidth', 1.5);
h4 = plot(tdata_plot, Data_nonlayer_incidence, 'ko', 'MarkerFaceColor', 'none', 'LineWidth', 1.5);
title('Non-layer Farms', 'Interpreter', 'latex', 'FontSize', 18);
legend([h1(1) h2(1) h4 h3 pi_lo_ni], {'Noisy Data', 'Reconstructed Curves', 'Reported Data', 'Mean', '95\%PI'}, ...
'Interpreter', 'latex', 'Location', 'northwest', 'Color', 'none', 'FontSize', font_legend);
set(gca, 'FontSize', 17, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
pbaspect([1 1 1]);
date_axis(gca, t_start, t_mid, t_end, font_date);

saveFigurePDF(figure2, fullfile(results_dir, 'poultry_incidence_fit_nocontrol_IO.pdf'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Alpha parameters
alpha_panel_size = [1 1 9.6 9.6];
alpha_title_font = 16;
alpha_tick_font = 19;
figure4 = figure('Units', 'inches', 'Position', alpha_panel_size);
alpha_layout = tiledlayout(figure4, 2, 2, 'TileSpacing', 'loose', 'Padding', 'compact');
alpha_labels = {'\alpha_{\ell,\ell}', '\alpha_{n,\ell}', '\alpha_{\ell, n}', '\alpha_{n,n}'};
alpha_plot_order = [1 3 2 4];
axA = gobjects(1, 4); ttlA = gobjects(1, 4);

for tile_idx = 1:numel(alpha_plot_order)
j = alpha_plot_order(tile_idx);
nexttile(alpha_layout);
h = histogram(Alpha_params(:, j), 'Normalization', 'probability');
h.FaceColor = [0.35 0.55 0.78];
h.EdgeColor = [0.15 0.15 0.15];
h.FaceAlpha = 0.80;
h.LineWidth = 0.6;
pbaspect([1 1 1]);
ylim([0, max(h.Values) * 1.1]);
hold on;

mean_val = mean(Alpha_params(:, j));
ci_95 = prctile(Alpha_params(:, j), [2.5, 97.5]);

plot([mean_val, mean_val], ylim, 'r-', 'LineWidth', 2);
plot([ci_95(1), ci_95(1)], ylim, 'k--', 'LineWidth', 1.5);
plot([ci_95(2), ci_95(2)], ylim, 'k--', 'LineWidth', 1.5);
plot([alpha0(j), alpha0(j)], ylim, '-', 'Color', initial_guess_color, 'LineWidth', 2.8);

ttlA(tile_idx) = title(sprintf('$%s = %.3f \\;(%.3f, %.3f)$', alpha_labels{j}, mean_val, ci_95(1), ci_95(2)), ...
'Interpreter', 'latex', 'FontSize', alpha_title_font);
ax = gca;
axA(tile_idx) = ax;
set(ax, 'FontSize', alpha_tick_font, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1.2, 'Layer', 'top');
xl = xlim;
xlim(xl);
xticks_val = linspace(0, xl(2), 4);
set(ax, 'XTick', xticks_val);
xtick_labels = arrayfun(@(x) sprintf('%.2f', x), xticks_val, 'UniformOutput', false);
integer_ticks = abs(xticks_val - round(xticks_val)) < 1e-10;
xtick_labels(integer_ticks) = arrayfun(@(x) sprintf('%.0f', x), xticks_val(integer_ticks), 'UniformOutput', false);
set(ax, 'XTickLabel', xtick_labels);
end

fitHistFonts(axA, ttlA);
saveFigurePDF(figure4, fullfile(results_dir, 'params_alpha_nocontrol_IO.pdf'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Delta and phi parameters
sample_values = [Delta_params, Phi_params];
sample_labels = {'\delta_\ell', '\delta_n', '\phi'};
figure5 = figure('Units', 'inches', 'Position', [1 1 15 4]);

for j = 1:3
subplot(1, 3, j);
h = histogram(sample_values(:, j), 'Normalization', 'probability');
ylim([0, max(h.Values) * 1.1]);
hold on;
mean_val = mean(sample_values(:, j));
ci_95 = prctile(sample_values(:, j), [2.5, 97.5]);
plot([mean_val, mean_val], ylim, 'r-', 'LineWidth', 2);
plot([ci_95(1), ci_95(1)], ylim, 'k--', 'LineWidth', 1.5);
plot([ci_95(2), ci_95(2)], ylim, 'k--', 'LineWidth', 1.5);
title(sprintf('$%s = %.3f \\;(%.3f, %.3f)$', sample_labels{j}, mean_val, ci_95(1), ci_95(2)), ...
'Interpreter', 'latex', 'FontSize', 16);
xlabel(sprintf('$%s$', sample_labels{j}), 'Interpreter', 'latex', 'FontSize', 16);
ylabel('Probability', 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 14, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
end

saveFigurePDF(figure5, fullfile(results_dir, 'params_delta_phi_nocontrol_IO.pdf'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Time-dependent beta parameters
figure6 = figure('Units', 'inches', 'Position', [1 1 10 4]);
beta_date_font = font_date + 2;
beta_legend_font = font_legend + 2;
beta_axis_font = 19;
beta_ylabel_font = 22;
t_fine = linspace(a, b, 100);
t_fine_plot = t_start + days((t_fine - a) .* days(t_end - t_start) ./ (b - a));

beta_l_bundle = zeros(NumCurves, length(t_fine));
beta_n_bundle = zeros(NumCurves, length(t_fine));
for i = 1:NumCurves
beta_l_bundle(i,:) = beta_vec(t_fine, Beta_params(i, 1:m_beta_l)', a, haar_L);
beta_n_bundle(i,:) = beta_vec(t_fine, Beta_params(i, m_beta_l+1:m_beta_total)', a, haar_L);
end

subplot(1, 2, 1);
hold on;
hb_l = plot(t_fine_plot, beta_l_bundle', '-', 'Color', [rec_color_l 0.3], 'LineWidth', 0.8);
hm_l = plot(t_fine_plot, beta_vec(t_fine, beta_l_params_opt, a, haar_L), '-', 'Color', mean_color, 'LineWidth', 2);
hpi_l_lo = plot(t_fine_plot, quantile(beta_l_bundle, 0.025, 1), 'k--', 'LineWidth', 1.5);
plot(t_fine_plot, quantile(beta_l_bundle, 0.975, 1), 'k--', 'LineWidth', 1.5);
hinit_l = plot(t_fine_plot, beta_vec(t_fine, beta_l_0, a, haar_L), '-.', 'Color', initial_guess_color, 'LineWidth', 2.2);
ylabel('$\beta_\ell(t)$', 'Interpreter', 'latex', 'FontSize', beta_ylabel_font);
legend([hb_l(1) hm_l hpi_l_lo hinit_l], {'Reconstructed Curves', 'Mean', '95\%PI', 'Initial Guess'}, ...
'Interpreter', 'latex', 'Location', 'northwest', 'Color', 'none', 'FontSize', beta_legend_font);
set(gca, 'FontSize', beta_axis_font, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1.2, 'Layer', 'top');
date_axis(gca, t_start, t_mid, t_end, beta_date_font);

subplot(1, 2, 2);
hold on;
hb_n = plot(t_fine_plot, beta_n_bundle', '-', 'Color', [rec_color_n 0.3], 'LineWidth', 0.8);
hm_n = plot(t_fine_plot, beta_vec(t_fine, beta_n_params_opt, a, haar_L), '-', 'Color', mean_color, 'LineWidth', 2);
hpi_n_lo = plot(t_fine_plot, quantile(beta_n_bundle, 0.025, 1), 'k--', 'LineWidth', 1.5);
plot(t_fine_plot, quantile(beta_n_bundle, 0.975, 1), 'k--', 'LineWidth', 1.5);
hinit_n = plot(t_fine_plot, beta_vec(t_fine, beta_n_0, a, haar_L), '-.', 'Color', initial_guess_color, 'LineWidth', 2.2);
ylabel('$\beta_n(t)$', 'Interpreter', 'latex', 'FontSize', beta_ylabel_font);
legend([hb_n(1) hm_n hpi_n_lo hinit_n], {'Reconstructed Curves', 'Mean', '95\%PI', 'Initial Guess'}, ...
'Interpreter', 'latex', 'Location', 'northwest', 'Color', 'none', 'FontSize', beta_legend_font);
set(gca, 'FontSize', beta_axis_font, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1.2, 'Layer', 'top');
date_axis(gca, t_start, t_mid, t_end, beta_date_font);

saveFigurePDF(figure6, fullfile(results_dir, 'beta_time_dependent_nocontrol_IO.pdf'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Functions
function q = Phi_poultry(theta, tspan, X0, m_beta_l, m_beta_n, phi, delta, Np, a, L, ...
weight_incidence_l, weight_cumulative_l, weight_incidence_n, weight_cumulative_n, N_w, I_w, tw)

q_all = I_poultry(theta, tspan, X0, m_beta_l, m_beta_n, phi, delta, Np, a, L, N_w, I_w, tw);
ndata = length(tspan);
q = [q_all(1:ndata)*weight_incidence_l; q_all(ndata+1:2*ndata)*weight_cumulative_l; ...
q_all(2*ndata+1:3*ndata)*weight_incidence_n; q_all(3*ndata+1:end)*weight_cumulative_n];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function q = I_poultry(theta, tspan, X0, m_beta_l, m_beta_n, phi, delta, Np, a, L, N_w, I_w, tw)

beta_l_params = theta(1:m_beta_l);
beta_n_params = theta(m_beta_l+1:m_beta_l+m_beta_n);
alpha = theta(m_beta_l+m_beta_n+1:m_beta_l+m_beta_n+4);

t = tspan(:);
yp = zeros(length(t), length(X0));
yp(1,:) = X0(:)';
dt_euler = 0.05;
nt = length(t);
T_e = zeros(sum(ceil(diff(t)/dt_euler)) + 2*nt, 1);
DT_e = T_e;
first_e = zeros(nt-1, 1);
last_e = first_e;
s = 0;
for k = 1:nt-1
t_current = t(k);
first_e(k) = s + 1;
while t_current < t(k+1)
dt = min(dt_euler, t(k+1) - t_current);
s = s + 1;
T_e(s) = t_current;
DT_e(s) = dt;
t_current = t_current + dt;
end
last_e(k) = s;
end
T_e = T_e(1:s);
DT_e = DT_e(1:s);
Iw_e = spline(tw, I_w, T_e);
beta_l_e = beta_vec(T_e, beta_l_params, a, L);
beta_n_e = beta_vec(T_e, beta_n_params, a, L);

alpha_ll = alpha(1); alpha_nl = alpha(2); alpha_ln = alpha(3); alpha_nn = alpha(4);
N_l = Np(1); N_n = Np(2);
delta_l = delta(1); delta_n = delta(2);
y_current = X0(:);
for k = 1:nt-1
for j = first_e(k):last_e(k)
S_l = y_current(1); S_n = y_current(2);
I_l = y_current(3); I_n = y_current(4);
C_l = y_current(5); C_n = y_current(6);
inc_layer = beta_l_e(j)*S_l*Iw_e(j)/N_w + alpha_ll*S_l*I_l/N_l + alpha_ln*S_l*I_n/N_n;
inc_nonlayer = beta_n_e(j)*S_n*Iw_e(j)/N_w + alpha_nl*S_n*I_l/N_l + alpha_nn*S_n*I_n/N_n;
dydt = [-inc_layer + delta_l*C_l; -inc_nonlayer + delta_n*C_n; ...
inc_layer - phi*I_l; inc_nonlayer - phi*I_n; ...
phi*I_l - delta_l*C_l; phi*I_n - delta_n*C_n];
y_current = y_current + DT_e(j)*dydt;
end
yp(k+1,:) = y_current';
end

S_l = yp(:,1); S_n = yp(:,2);
I_l = yp(:,3); I_n = yp(:,4);

% incidence at the data times
Iw_d = spline(tw, I_w, t);
beta_l_d = beta_vec(t, beta_l_params, a, L);
beta_n_d = beta_vec(t, beta_n_params, a, L);
inc_l = beta_l_d.*S_l.*Iw_d/N_w + alpha_ll*S_l.*I_l/N_l + alpha_ln*S_l.*I_n/N_n;
inc_n = beta_n_d.*S_n.*Iw_d/N_w + alpha_nl*S_n.*I_l/N_l + alpha_nn*S_n.*I_n/N_n;

q_incidence = [inc_l, inc_n];
q_cumulative = cumsum(q_incidence, 1);
q = [q_incidence(:,1); q_cumulative(:,1); q_incidence(:,2); q_cumulative(:,2)];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function yy = beta_vec(t, theta, a, L)
m = length(theta);
max_level = round(log2(m));
tau = t - a;
scale = 2^max_level;
z = (scale * tau) / L;
k = floor(z);
yy = theta(k + 1) * scale;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function date_axis(ax, t_start, t_mid, t_end, date_fontsize)
xlim(ax, [t_start t_end]);
xticks(ax, [t_start t_mid t_end]);
xticklabels(ax, []);

text(ax, 0, -0.035, datestr(t_start, 'mmm yyyy'), ...
'Units', 'normalized', ...
'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
'Interpreter', 'latex', 'FontSize', date_fontsize, 'Clipping', 'off');

text(ax, 0.5, -0.035, datestr(t_mid, 'mmm yyyy'), ...
'Units', 'normalized', ...
'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
'Interpreter', 'latex', 'FontSize', date_fontsize, 'Clipping', 'off');

text(ax, 1, -0.035, datestr(t_end, 'mmm yyyy'), ...
'Units', 'normalized', ...
'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
'Interpreter', 'latex', 'FontSize', date_fontsize, 'Clipping', 'off');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function saveFigurePDF(figHandle, filePath)
exportgraphics(figHandle, filePath, 'ContentType', 'vector');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fitHistFonts(ax, ttl)
for it = 1:4
r = zeros(1, numel(ttl));
for j = 1:numel(ttl)
set(ttl(j), 'Units', 'pixels');
e = get(ttl(j), 'Extent');
p = getpixelposition(ax(j));
r(j) = e(3) / min(p(3), p(4));
set(ttl(j), 'Units', 'data');
end
fs = get(ttl(1), 'FontSize') / max(r);
set(ax, 'FontSize', fs);
set(ttl, 'FontSize', fs);
drawnow;
end
end
