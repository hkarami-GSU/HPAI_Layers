clc; clear; close all;
format long
warning('off','all')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
t0 = -1*pi/4;   
A1 = 117959600;
A2 = 215292600;
tdata = (1:42)';
a = min(tdata);
eta = 0.2;
mu = 0.003;
dt = 0.001;

rho_range = [0.0001 0.005];

noise_level_incidence = 0.15;
noise_level_cumulative = 0.05;
NumCurves = 100;

wbird = readmatrix('CA_w.xlsx');
DataI = wbird(:,2);
DataC = cumsum(DataI);
ndata = length(tdata);

I0_div = 6;  % I(0) = Data(0)/(I0_div*rho), D(0) = Data(0)/rho - I(0)

theta0 = [1.5; 3; 1.3];
lb = [1e-6; 1e-6; 1e-3];
ub = [Inf;  Inf;  Inf];

%  [incidence*weight; cumulative*weight]
weight = [200; 25];

results_dir = 'Results_Wildbird_CA';
mkdir(results_dir);

options = optimoptions('lsqnonlin', ...
'Algorithm', 'levenberg-marquardt', ...
'Display', 'off', ...
'MaxIterations', 200, ...
'FunctionTolerance', 1e-6, ...
'StepTolerance', 1e-6);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Normalization for noise
mean_incidence = mean(abs(DataI(DataI > 0)));
mean_cumulative = mean(abs(DataC(DataC > 0)));
noise_incidence = noise_level_incidence * mean_incidence;
noise_cumulative = noise_level_cumulative * mean_cumulative;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Generate noisy bootstrap datasets
curves_incidence = zeros(ndata, NumCurves);
curves_cumulative = zeros(ndata, NumCurves);

rng(0);
for i = 1:NumCurves
noisy_inc = DataI + normrnd(0, noise_incidence, ndata, 1);
noisy_inc(noisy_inc < 0) = 0;
noisy_cum = DataC + normrnd(0, noise_cumulative, ndata, 1);
noisy_cum(noisy_cum < 0) = 0;
curves_incidence(:, i) = noisy_inc;
curves_cumulative(:, i) = noisy_cum;
end
ExpData = [curves_incidence*weight(1); curves_cumulative*weight(2)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sample rho for each bootstrap
rng(5001);
rho_all = rho_range(1) + (rho_range(2)-rho_range(1))*rand(NumCurves,1);

N0 = (A1+A2)/2 + (A2-A1)/2*sin((pi/6)*a - t0);
I0_all = DataI(1)/I0_div./rho_all;
X0_all = [N0 - I0_all, I0_all];


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN
theta_all = zeros(NumCurves, 3);
parfor i = 1:NumCurves
ObsData = ExpData(:,i);
X0_i = X0_all(i,:)';
rho_i = rho_all(i);
th = lsqnonlin(@(theta) residual_single(theta,A1,A2,t0,tdata,X0_i,weight,dt,ObsData,i,eta,mu,rho_i), ...
theta0,lb,ub,options);
theta_all(i,:) = th';
fprintf('Curve %d/%d: sigma=%.4f, gamma_wr=%.4f, gamma_wd=%.4f\n', i, NumCurves, th(1), th(2), th(3));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1: Histograms of estimated parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
font_main   = 18;
font_axis   = 15;
font_legend = 12;
font_date   = 14;
line_mean   = 1.5;
line_thin   = 1.0;
marker_size = 4;
initial_guess_color = [0.55 0.27 0.07];
col_data  = [0 0 0];
col_mean  = [0.69 0.00 0.13];
col_alpha = 0.80;
col_ens2  = [0.84 0.81 0.92];
col_ens3  = [0.65 0.78 0.88];
noisy_color = [0.82 0.56 0.18];

hist_size = [15, 4];
figHist = figure('Units', 'inches', 'Position', [1 1 hist_size(1) hist_size(2)]);
param_names = {'\sigma', '\gamma_{r}', '\gamma_{d}'};
axH = gobjects(1,3); ttl = gobjects(1,3);

for j = 1:3
axH(j) = subplot(1,3,j);
h = histogram(theta_all(:,j), 'Normalization', 'probability');
ylims = [0, max(h.Values)*1.1];
ylim(ylims);
hold on
mean_val = mean(theta_all(:,j));
ci_95 = prctile(theta_all(:,j), [2.5, 97.5]);
plot([mean_val, mean_val], ylim, 'r-', 'LineWidth', 2)
plot([ci_95(1), ci_95(1)], ylim, 'k--', 'LineWidth', 1.5)
plot([ci_95(2), ci_95(2)], ylim, 'k--', 'LineWidth', 1.5)
plot([theta0(j), theta0(j)], ylims, 'Color', initial_guess_color, 'LineWidth', 2.8)
ttl(j) = title(sprintf('$%s = %.3f \\;(%.3f, %.3f)$', param_names{j}, mean_val, ci_95(1), ci_95(2)), ...
'Interpreter', 'latex', 'FontSize', font_main);
set(gca, 'FontSize', font_axis, 'TickLabelInterpreter', 'latex', 'Box', 'on');
if j == 1
xl = xlim;
xlim([min(1.5, min(theta_all(:,1))), xl(2)]);
end
end
fitHistFonts(axH, ttl, hist_size(1));

saveFigUsual(figHist, fullfile(results_dir, 'wildbird_bootstrap_hist_CA'), hist_size(1), hist_size(2));

figHist2 = figure;
h = histogram(rho_all, 'Normalization', 'probability');
ylim([0, max(h.Values)*1.1]);
hold on
mean_val = mean(rho_all);
ci_95 = prctile(rho_all, [2.5, 97.5]);
plot([mean_val, mean_val], ylim, 'r-', 'LineWidth', 2)
plot([ci_95(1), ci_95(1)], ylim, 'k--', 'LineWidth', 1.5)
plot([ci_95(2), ci_95(2)], ylim, 'k--', 'LineWidth', 1.5)
title(sprintf('$\\rho = %.4f \\;(%.4f, %.4f)$', mean_val, ci_95(1), ci_95(2)), ...
'Interpreter', 'latex', 'FontSize', font_main);
set(gca, 'FontSize', font_axis, 'TickLabelInterpreter', 'latex', 'Box', 'on');

saveFigUsual(figHist2, fullfile(results_dir, 'wildbird_bootstrap_hist_rho_CA'), 5, 4);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 2: Time series panel (incidence + cumulative)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tfine_ref = (tdata(1):dt:tdata(end))';

all_inc_fine = zeros(NumCurves, length(tfine_ref));
all_cum_fine = zeros(NumCurves, length(tfine_ref));
Iw_bundle = zeros(ndata, NumCurves);

parfor b = 1:NumCurves
rng(b);
[~, incfine, Ifine] = Phi_wbird(theta_all(b,:)', A1, A2, t0, tdata, X0_all(b,:)', weight, dt, eta, mu, rho_all(b));
all_inc_fine(b,:) = incfine(:)';
all_cum_fine(b,:) = cumsum(incfine(:)' * dt);
Iw_bundle(:,b) = interp1(tfine_ref, Ifine, tdata, 'linear');
end

Iw_variable_names = [{'Time'}, arrayfun(@(b) sprintf('I_w_%d', b), 1:NumCurves, 'UniformOutput', false)];
writetable(array2table([tdata - tdata(1), Iw_bundle], 'VariableNames', Iw_variable_names), fullfile(results_dir, 'I_w_CA.xlsx'));

q = @(X,p) quantile(X, p, 1);

start_date = datetime(2022, 8, 1);
tdata_plot = start_date + calmonths(tdata - 1);
tfine_plot = start_date + calmonths(0) + days((tfine_ref - 1) * 30.4375);

t_start = tdata_plot(1);
t_end   = tdata_plot(end);
t_mid   = t_start + (t_end - t_start)/2;

panel_size = [8.8, 5.4];
figure1 = figure('Units','inches','Position',[1 1 panel_size(1) panel_size(2)]);

% --- Subplot 1: Incidence ---
subplot(1,2,1)
hold on
h0_inc = plot(tdata_plot, curves_incidence, 'Color', [noisy_color 0.35], 'LineWidth', 0.9);
line1_inc = plot(tfine_plot, all_inc_fine', 'Color', [col_ens2 col_alpha], 'LineWidth', line_thin);
line2_inc = plot(tfine_plot, mean(all_inc_fine, 1), '-', 'Color', col_mean, 'LineWidth', line_mean);
line3_inc = plot(tdata_plot, DataI, 'o', 'MarkerEdgeColor', col_data, 'MarkerFaceColor', 'none', ...
'LineWidth', 1.2, 'MarkerSize', marker_size);
pi_inclo = plot(tfine_plot, q(all_inc_fine, 0.025), 'k--', 'Color', col_data, 'LineWidth', 1.2);
plot(tfine_plot, q(all_inc_fine, 0.975), 'k--', 'Color', col_data, 'LineWidth', 1.2);
ylim([0 200]);

ylabel('Incidence (Wild Birds)', 'Interpreter', 'latex', 'FontSize', font_main);
xlim([t_start t_end]); xticks([t_start t_mid t_end]);
set(gca, 'XTickLabel', []);
text(t_start, min(ylim), datestr(t_start,'mmm yyyy'),'HorizontalAlignment','left', 'VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_mid,   min(ylim), datestr(t_mid,  'mmm yyyy'),'HorizontalAlignment','center','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_end,   min(ylim), datestr(t_end,  'mmm yyyy'),'HorizontalAlignment','right','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
legend([h0_inc(1) line1_inc(1) line3_inc line2_inc pi_inclo], {'Noisy Data', 'Reconstructed Curves', 'Reported Data', 'Mean', '95\%PI'}, ...
'Interpreter','latex','Location','northeast','Color','none','FontSize',font_legend);
set(gca, 'FontSize', font_axis, 'TickLabelInterpreter', 'latex', 'Box', 'on');
pbaspect([1 1 1]);

% --- Subplot 2: Cumulative ---
subplot(1,2,2)
hold on
h0_cum = plot(tdata_plot, curves_cumulative, 'Color', [noisy_color 0.35], 'LineWidth', 0.9);
line1 = plot(tfine_plot, all_cum_fine', 'Color', [col_ens3 col_alpha], 'LineWidth', line_thin);
line2 = plot(tfine_plot, mean(all_cum_fine, 1), '-', 'Color', col_mean, 'LineWidth', line_mean);
line3 = plot(tdata_plot, DataC, 'o', 'MarkerEdgeColor', col_data, 'MarkerFaceColor', 'none', ...
'LineWidth', 1.2, 'MarkerSize', marker_size);
pi_Clo = plot(tfine_plot, q(all_cum_fine, 0.025), 'k--', 'Color', col_data, 'LineWidth', 1.2);
plot(tfine_plot, q(all_cum_fine, 0.975), 'k--', 'Color', col_data, 'LineWidth', 1.2);

ylabel('Cumulative (Wild Birds)', 'Interpreter', 'latex', 'FontSize', font_main);
xlim([t_start t_end]); xticks([t_start t_mid t_end]);
set(gca, 'XTickLabel', []);
text(t_start, min(ylim), datestr(t_start,'mmm yyyy'),'HorizontalAlignment','left', 'VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_mid,   min(ylim), datestr(t_mid,  'mmm yyyy'),'HorizontalAlignment','center','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_end,   min(ylim), datestr(t_end,  'mmm yyyy'),'HorizontalAlignment','right','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
legend([h0_cum(1) line1(1) line3 line2 pi_Clo], {'Noisy Data', 'Reconstructed Curves', 'Reported Data', 'Mean', '95\%PI'}, ...
'Interpreter','latex','Location','northwest','Color','none','FontSize',font_legend);
set(gca, 'FontSize', font_axis, 'TickLabelInterpreter', 'latex', 'Box', 'on');
pbaspect([1 1 1]);

saveFigUsual(figure1, fullfile(results_dir, 'wildbird_bootstrap_panel_CA'), panel_size(1), panel_size(2));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function r = residual_single(theta, A1, A2, t0, tdata, X0, weight, dt, Data, rngSeed, eta, mu, rho)
rng(rngSeed);
r = Phi_wbird(theta, A1, A2, t0, tdata, X0, weight, dt, eta, mu, rho) - Data;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [q, incfine, Ifine] = Phi_wbird(theta, A1, A2, t0, tdata, X0, weight, dt, eta, mu, rho)

sigma    = theta(1);
gamma_wr = theta(2);
gamma_wd = theta(3);

N_a = (A1 + A2)/2;

tfine = (tdata(1):dt:tdata(end))';
T    = length(tfine);

Sfine = zeros(T,1);
Ifine = zeros(T,1);
incfine = zeros(T,1);

Sfine(1) = X0(1);
Ifine(1) = X0(2);

for n = 1:T-1
Nprime = (A2-A1)/2 *(pi/6) * cos((pi/6)*tfine(n) - t0);

driftS = -sigma*Sfine(n)*Ifine(n)/N_a+ gamma_wr*Ifine(n) +Nprime;
driftI =  sigma*Sfine(n)*Ifine(n)/N_a -gamma_wr*Ifine(n) -gamma_wd*Ifine(n);

dW_S = sqrt(dt)* randn;
dW_I = sqrt(dt)* randn;

Sfine(n+1) = Sfine(n) +driftS*dt+ mu*Sfine(n)*dW_S;
Ifine(n+1) = Ifine(n)+ driftI*dt+ eta*Ifine(n)*dW_I;

incfine(n) = sigma*Sfine(n)*Ifine(n)/N_a;
end

incfine(end) = sigma*Sfine(end)*Ifine(end)/N_a;

incfine = rho*incfine;

incidence_obs = interp1(tfine, incfine, tdata, 'linear');

q = [incidence_obs*weight(1); cumsum(incidence_obs)*weight(2)];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function saveFigUsual(fig, out_path, width, height)
set(fig,'Units','inches','Position',[0 0 width height]);
set(fig,'PaperUnits','inches','PaperPosition',[0 0 width height],'PaperSize',[width height]);
set(fig,'Renderer','painters');
print(fig, out_path, '-dpdf', '-vector');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fitHistFonts(ax, ttl, fig_width)
for it = 1:4
r = zeros(1, numel(ttl));
for j = 1:numel(ttl)
set(ttl(j), 'Units', 'points');
e = get(ttl(j), 'Extent');
p = get(ax(j), 'Position');
r(j) = e(3) / (p(3) * fig_width * 72);
set(ttl(j), 'Units', 'data');
end
fs = get(ttl(1), 'FontSize') / max(r);
set(ax, 'FontSize', fs);
set(ttl, 'FontSize', fs);
end
set(ax, 'PositionConstraint', 'innerposition');
end
