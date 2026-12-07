clc; clear; close all;
format long
warning('off', 'all')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
m = 15;
theta0 = zeros(m, 1);
theta0(1) = 0.9;
num_cost_functions = 3;
dt_euler = 0.05;

main_setting = struct('p', 1/15, 'lambda', 0.2, 'omega', 1, 'chi', 0.95, 'mu', 0.75);

lambda_values = [0.2; 0.7; 1.2; 1.7; 2.2];
omega_values  = [0; 1; 2; 3; 4];
chi_values    = [0.55; 0.65; 0.75; 0.85; 0.95];
mu_values     = [0.55; 0.65; 0.75; 0.85; 0.95];

options = optimoptions('lsqnonlin', ...
'Algorithm', 'levenberg-marquardt', ...
'InitDamping', 1e2, ...
'Display', 'off', ...
'FunctionTolerance', 1e-12, ...
'StepTolerance', 1e-12, ...
'MaxIterations', 20);

results_dir = 'Results_Control_CA';
mkdir(results_dir);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
E = load(fullfile('Results_Poultry_CA', 'poultry_results_CA.mat'));
num_curves = size(E.Alpha_params, 1);

alpha_ll_all = E.Alpha_params(:, 1);
alpha_nl_all = E.Alpha_params(:, 2);
alpha_ln_all = E.Alpha_params(:, 3);
alpha_nn_all = E.Alpha_params(:, 4);
phi_all = E.Phi_params;
delta_l_all = E.Delta_params(:, 1);
delta_n_all = E.Delta_params(:, 2);

a = E.a;
b = E.b;
tau = (a:1:b)';
n_tau = numel(tau);

N_l = E.Np(1);
N_n = E.Np(2);
Nwbar = E.N_w;

Iw_table = readtable(fullfile('Results_Wildbird_CA', 'I_w_CA.xlsx'));
I_w_mean = mean(Iw_table{:, 2:end}, 2);

poultry_data = readtable('poultry_summary_by_flocktype.xlsx');
Data_n_incidence = poultry_data.California_broiler;
Data_l_incidence = poultry_data.California_layer;
Data_incidence = [Data_l_incidence, Data_n_incidence];

I_l0 = Data_l_incidence(1);
I_n0 = Data_n_incidence(1);
S_l0 = N_l - I_l0;
V_l0 = 0;
J_l0 = 0;
C_l0 = 0;
S_n0 = N_n - I_n0;
C_n0 = 0;
Y0 = [S_l0; V_l0; I_l0; J_l0; C_l0; S_n0; I_n0; C_n0];
Pn = [-1; -1; zeros(6, 1)];

tau_dates = datetime(2022, 8, 1) + calmonths(tau - 1);
[Data_bird_incidence, Avg_bird_population] = load_bird_case_data(tau_dates);
reported = sum(Data_bird_incidence, 1);
reported(3) = reported(1) + reported(2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[Tf, Df, Kf] = forward_grid(tau, dt_euler);
[Tb, Db, Kb] = backward_grid(tau, dt_euler);
Iw_f = spline(tau, I_w_mean, Tf);
Iw_b = spline(tau, I_w_mean, Tb);
Iw_n = spline(tau, I_w_mean, tau);
Lf = leg_basis(m, Tf, a, b);
Lb = leg_basis(m, Tb, a, b);
Ln = leg_basis(m, tau, a, b);
t_plot = linspace(a, b, 1000)';
Lp = leg_basis(m, t_plot, a, b);

beta_l_f = zeros(numel(Tf), num_curves);
beta_n_f = zeros(numel(Tf), num_curves);
beta_l_b = zeros(numel(Tb), num_curves);
beta_n_b = zeros(numel(Tb), num_curves);
beta_l_n = zeros(n_tau, num_curves);
beta_n_n = zeros(n_tau, num_curves);
for c = 1:num_curves
beta_l_params = E.Beta_params(c, 1:E.m_beta_l)';
beta_n_params = E.Beta_params(c, E.m_beta_l+1:E.m_beta_l+E.m_beta_n)';
beta_l_f(:, c) = beta_vec(Tf, beta_l_params, a, E.haar_L);
beta_n_f(:, c) = beta_vec(Tf, beta_n_params, a, E.haar_L);
beta_l_b(:, c) = beta_vec(Tb, beta_l_params, a, E.haar_L);
beta_n_b(:, c) = beta_vec(Tb, beta_n_params, a, E.haar_L);
beta_l_n(:, c) = beta_vec(tau, beta_l_params, a, E.haar_L);
beta_n_n(:, c) = beta_vec(tau, beta_n_params, a, E.haar_L);
end

x_tau = datenum(tau_dates);
t_start = x_tau(1);
t_end = x_tau(end);
t_mid = t_start + (t_end - t_start) / 2;
x_plot = t_start + (t_plot - a) ./ (b - a) .* (t_end - t_start);
colors = [0.20, 0.60, 0.90; 0.95, 0.35, 0.15; 0.15, 0.75, 0.35];
labels = {'Control 1', 'Control 2', 'Control 3'};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vars = {'p', 'chi', 'mu', 'lambda', 'omega'};

n_l = numel(lambda_values);
lambda_rows = table(repmat(main_setting.p, n_l, 1), repmat(main_setting.chi, n_l, 1), repmat(main_setting.mu, n_l, 1), ...
lambda_values, repmat(main_setting.omega, n_l, 1), 'VariableNames', vars);

n_o = numel(omega_values);
omega_rows = table(repmat(main_setting.p, n_o, 1), repmat(main_setting.chi, n_o, 1), repmat(main_setting.mu, n_o, 1), ...
repmat(main_setting.lambda, n_o, 1), omega_values, 'VariableNames', vars);

n_c = numel(chi_values);
chi_rows = table(repmat(main_setting.p, n_c, 1), chi_values, repmat(main_setting.mu, n_c, 1), ...
repmat(main_setting.lambda, n_c, 1), repmat(main_setting.omega, n_c, 1), 'VariableNames', vars);

n_m = numel(mu_values);
mu_rows = table(repmat(main_setting.p, n_m, 1), repmat(main_setting.chi, n_m, 1), mu_values, ...
repmat(main_setting.lambda, n_m, 1), repmat(main_setting.omega, n_m, 1), 'VariableNames', vars);

sweep_rows = {lambda_rows, omega_rows, chi_rows, mu_rows};
[simConfigs, ~, sim_of_row] = unique(vertcat(sweep_rows{:}), 'rows', 'stable');
num_sims = height(simConfigs);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Main
num_jobs = num_curves * num_cost_functions;
job_curve = repelem((1:num_curves)', num_cost_functions, 1);
job_cost = repmat((1:num_cost_functions)', num_curves, 1);
birds = zeros(num_sims, 3);
reduction = zeros(num_sims, 3);

for sim_idx = 1:num_sims
p = simConfigs.p(sim_idx);
chi = simConfigs.chi(sim_idx);
mu = simConfigs.mu(sim_idx);
lambda = simConfigs.lambda(sim_idx);
omega = simConfigs.omega(sim_idx);

output_folder = fullfile(results_dir, sprintf('p_%s_chi_%s_mu_%s_lambda_%s_omega_%s', ...
format_value_for_name(p), format_value_for_name(chi), format_value_for_name(mu), ...
format_value_for_name(lambda), format_value_for_name(omega)));
mkdir(output_folder);

fprintf('Optimizing configuration %d of %d: p=%.6g chi=%.6g mu=%.6g lambda=%.6g omega=%.6g\n', ...
sim_idx, num_sims, p, chi, mu, lambda, omega);

job_out = cell(num_jobs, 1);
parfor jj = 1:num_jobs
c = job_curve(jj);
num_control_fun = job_cost(jj);
job_out{jj} = optimize_curve(theta0, options, lambda, num_control_fun, p, chi, mu, omega, ...
delta_l_all(c), delta_n_all(c), phi_all(c), ...
alpha_ll_all(c), alpha_ln_all(c), alpha_nl_all(c), alpha_nn_all(c), ...
beta_l_f(:, c), beta_n_f(:, c), beta_l_b(:, c), beta_n_b(:, c), beta_l_n(:, c), beta_n_n(:, c), ...
Iw_f, Iw_b, Iw_n, Lf, Lb, Ln, Tb, Df, Kf, Db, Kb, tau, Y0, Pn, N_l, N_n, Nwbar);
end

u_plot_all = zeros(numel(t_plot), num_cost_functions, num_curves);
Incidence_all = zeros(n_tau, 2, num_cost_functions, num_curves);
for jj = 1:num_jobs
c = job_curve(jj);
s = job_cost(jj);
u_plot_all(:, s, c) = (job_out{jj}.theta' * Lp)';
Incidence_all(:, :, s, c) = job_out{jj}.inc;
end

control_figure(fullfile(output_folder, 'Control_all_CA_MC.pdf'), x_plot, u_plot_all, colors, labels, ...
t_start, t_mid, t_end);
matrix_figure(fullfile(output_folder, 'Cumulative_Farms_Birds_CA_MC.pdf'), Incidence_all, Data_incidence, ...
Data_bird_incidence, Avg_bird_population, x_tau, colors, labels, t_start, t_mid, t_end);

layer_raw = reshape(sum(Incidence_all(:, 1, :, :) .* Avg_bird_population(:, 1), 1), num_cost_functions, num_curves);
nonlayer_raw = reshape(sum(Incidence_all(:, 2, :, :) .* Avg_bird_population(:, 2), 1), num_cost_functions, num_curves);
losses = {layer_raw, nonlayer_raw, layer_raw + nonlayer_raw};
for k = 1:3
per_curve = mean(losses{k}, 1);
birds(sim_idx, k) = mean(per_curve);
reduction(sim_idx, k) = mean(100 .* (reported(k) - per_curve) ./ reported(k));
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Tables
table_file = fullfile(results_dir, 'Tables_Control_CA.xlsx');
parameter_names = {'lambda', 'omega', 'chi', 'mu'};
sheet_names = {'Lambda', 'Omega', 'Chi', 'Mu'};
symbols = {char(955), char(969), char(967), char(956)};
value_formats = {'%.4g', '%.4g', '%.2f', '%.2f'};
descriptions = {[symbols{1} ', the weight associated with the cost function c(u)'], ...
[symbols{2} ', the weight associated with the culling cost ' char(966) '(I_' char(8467) '+J_' char(8467) ')'], ...
[symbols{3} ', vaccine efficacy against HPAI infection'], ...
[symbols{4} ', vaccine efficacy in reducing viral shedding']};

first_row = 0;
for k = 1:4
n_k = height(sweep_rows{k});
idx = sim_of_row(first_row + (1:n_k));
first_row = first_row + n_k;
values = sweep_rows{k}.(parameter_names{k});
fixed = {};
for j = setdiff(1:4, k)
fixed{end+1} = sprintf(['%s=' value_formats{j}], symbols{j}, main_setting.(parameter_names{j}));
end

C = repmat({''}, n_k + 3, 7);
C{1, 1} = sprintf('No Vaccination: Layers = %s; Non-layers = %s; Total = %s', ...
int_str(reported(1)), int_str(reported(2)), int_str(reported(3)));
C(2, :) = {symbols{k}, 'Layer cases', 'Drop (%)', 'Non-layer cases', 'Drop (%)', 'Total cases', 'Drop (%)'};
for i = 1:n_k
C(2+i, :) = {sprintf(value_formats{k}, values(i)), ...
int_str(birds(idx(i), 1)), sprintf('%.2f', reduction(idx(i), 1)), ...
int_str(birds(idx(i), 2)), sprintf('%.2f', reduction(idx(i), 2)), ...
int_str(birds(idx(i), 3)), sprintf('%.2f', reduction(idx(i), 3))};
end
C{n_k + 3, 1} = sprintf(['California: sensitivity analysis for %s, for layer, non-layer, and total bird cases ' ...
'(mean over the %d bootstrap parameter sets and the three cost functions) vs. real-life scenario, given p=1/15, %s.'], ...
descriptions{k}, num_curves, strjoin(fixed, ', '));
writecell(C, table_file, 'Sheet', sheet_names{k});
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FUNCTION DEFINITIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function R = optimize_curve(theta0, options, lambda, s, p, chi, mu, omega, ...
delta_l, delta_n, phi, alpha_ll, alpha_ln, alpha_nl, alpha_nn, ...
bl_f, bn_f, bl_b, bn_b, bl_n, bn_n, Iw_f, Iw_b, Iw_n, Lf, Lb, Ln, Tb, Df, Kf, Db, Kb, ...
tau, Y0, Pn, N_l, N_n, Nwbar)
fun = @(theta) U(theta, lambda, s, p, chi, mu, omega, delta_l, delta_n, phi, ...
alpha_ll, alpha_ln, alpha_nl, alpha_nn, bl_f, bn_f, bl_b, bn_b, Iw_f, Iw_b, ...
Lf, Lb, Ln, Tb, Df, Kf, Db, Kb, tau, Y0, Pn, N_l, N_n, Nwbar);
theta = lsqnonlin(fun, theta0, [], [], options);

u_f = (theta' * Lf)';
Y = solve_state_system(u_f, bl_f, bn_f, Iw_f, Df, Kf, Y0, p, chi, mu, delta_l, delta_n, phi, ...
N_l, N_n, Nwbar, alpha_ll, alpha_ln, alpha_nl, alpha_nn);
[il, in] = compute_incidence(Y, bl_n, bn_n, Iw_n, chi, mu, N_l, N_n, Nwbar, ...
alpha_ll, alpha_ln, alpha_nl, alpha_nn);

R.theta = theta;
R.inc = [il, in];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function q = U(theta, lambda, s, p, chi, mu, omega, delta_l, delta_n, phi, ...
alpha_ll, alpha_ln, alpha_nl, alpha_nn, bl_f, bn_f, bl_b, bn_b, Iw_f, Iw_b, ...
Lf, Lb, Ln, Tb, Df, Kf, Db, Kb, tau, Y0, Pn, N_l, N_n, Nwbar)
u_f = (theta' * Lf)';
u_b = (theta' * Lb)';
u_n = (theta' * Ln)';
Y = solve_state_system(u_f, bl_f, bn_f, Iw_f, Df, Kf, Y0, p, chi, mu, delta_l, delta_n, phi, ...
N_l, N_n, Nwbar, alpha_ll, alpha_ln, alpha_nl, alpha_nn);
P = solve_adjoint_system(Y, tau, Tb, u_b, bl_b, bn_b, Iw_b, Db, Kb, Pn, p, chi, mu, ...
delta_l, delta_n, phi, omega, N_l, N_n, Nwbar, alpha_ll, alpha_ln, alpha_nl, alpha_nn);
q = p .* Y(:, 1) .* (P(:, 2) - P(:, 1)) ...
+ lambda .* g(u_n, s);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Y = solve_state_system(u_f, bl_f, bn_f, Iw_f, Df, Kf, Y0, p, chi, mu, ...
delta_l, delta_n, phi, N_l, N_n, Nwbar, alpha_ll, alpha_ln, alpha_nl, alpha_nn)
n = size(Kf, 1) + 1;
Y = zeros(n, numel(Y0));
Y(1, :) = Y0(:)';
y = Y0(:);
for k = 1:n-1
for j = Kf(k, 1):Kf(k, 2)
S_l = y(1);
V_l = y(2);
I_l = y(3);
J_l = y(4);
C_l = y(5);
S_n = y(6);
I_n = y(7);
C_n = y(8);
beta_l_t = bl_f(j);
beta_n_t = bn_f(j);
I_w_t = Iw_f(j);
u_t = u_f(j);

dS_l = -beta_l_t * S_l * I_w_t / Nwbar ...
- alpha_ll * S_l * I_l / N_l ...
- alpha_ll * (1 - mu) * S_l * J_l / N_l ...
- alpha_ln * S_l * I_n / N_n ...
- p * u_t * S_l ...
+ delta_l * C_l;

dV_l = p * u_t * S_l ...
- beta_l_t * (1 - chi) * V_l * I_w_t / Nwbar ...
- alpha_ll * (1 - chi) * V_l * I_l / N_l ...
- alpha_ll * (1 - mu) * (1 - chi) * V_l * J_l / N_l ...
- alpha_ln * (1 - chi) * V_l * I_n / N_n;

dI_l = beta_l_t * S_l * I_w_t / Nwbar ...
+ alpha_ll * S_l * I_l / N_l ...
+ alpha_ll * (1 - mu) * S_l * J_l / N_l ...
+ alpha_ln * S_l * I_n / N_n ...
- phi * I_l;

dJ_l = beta_l_t * (1 - chi) * V_l * I_w_t / Nwbar ...
+ alpha_ll * (1 - chi) * V_l * I_l / N_l ...
+ alpha_ll * (1 - mu) * (1 - chi) * V_l * J_l / N_l ...
+ alpha_ln * (1 - chi) * V_l * I_n / N_n ...
- phi * J_l;

dC_l = phi * (I_l + J_l) - delta_l * C_l;

dS_n = -beta_n_t * S_n * I_w_t / Nwbar ...
- alpha_nl * S_n * I_l / N_l ...
- alpha_nl * (1 - mu) * S_n * J_l / N_l ...
- alpha_nn * S_n * I_n / N_n ...
+ delta_n * C_n;

dI_n = beta_n_t * S_n * I_w_t / Nwbar ...
+ alpha_nl * S_n * I_l / N_l ...
+ alpha_nl * (1 - mu) * S_n * J_l / N_l ...
+ alpha_nn * S_n * I_n / N_n ...
- phi * I_n;

dC_n = phi * I_n - delta_n * C_n;

y = y + Df(j) * [dS_l; dV_l; dI_l; dJ_l; dC_l; dS_n; dI_n; dC_n];
end
Y(k+1, :) = y';
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function P = solve_adjoint_system(Y, tau, Tb, u_b, bl_b, bn_b, Iw_b, Db, Kb, Pn, p_vacc, ...
chi, mu, delta_l, delta_n, phi, omega, N_l, N_n, Nwbar, alpha_ll, alpha_ln, alpha_nl, alpha_nn)
Yt = interp1(tau, Y, Tb, 'pchip', 'extrap');
n = size(Kb, 1) + 1;
Pback = zeros(n, numel(Pn));
Pback(1, :) = Pn(:)';
pc = Pn(:);
for k = 1:n-1
for j = Kb(k, 1):Kb(k, 2)
S_l = Yt(j, 1);
V_l = Yt(j, 2);
I_l = Yt(j, 3);
J_l = Yt(j, 4);
S_n = Yt(j, 6);
I_n = Yt(j, 7);

p1 = pc(1);
p2 = pc(2);
p3 = pc(3);
p4 = pc(4);
p5 = pc(5);
p6 = pc(6);
p7 = pc(7);
p8 = pc(8);

beta_l_t = bl_b(j);
beta_n_t = bn_b(j);
I_w_t = Iw_b(j);
u_t = u_b(j);

r_l = beta_l_t * I_w_t / Nwbar ...
+ alpha_ll * I_l / N_l ...
+ alpha_ll * (1 - mu) * J_l / N_l ...
+ alpha_ln * I_n / N_n;

r_n = beta_n_t * I_w_t / Nwbar ...
+ alpha_nl * I_l / N_l ...
+ alpha_nl * (1 - mu) * J_l / N_l ...
+ alpha_nn * I_n / N_n;

dp1 = (r_l + p_vacc * u_t) * p1 - p_vacc * u_t * p2 - r_l * p3;

dp2 = (1 - chi) * r_l * (p2 - p4);

dp3 = alpha_ll * S_l / N_l * (p1 - p3) ...
+ alpha_ll * (1 - chi) * V_l / N_l * (p2 - p4) ...
+ alpha_nl * S_n / N_l * (p6 - p7) ...
+ phi * p3 - phi * p5 - omega * phi;

dp4 = alpha_ll * (1 - mu) * S_l / N_l * (p1 - p3) ...
+ alpha_ll * (1 - mu) * (1 - chi) * V_l / N_l * (p2 - p4) ...
+ alpha_nl * (1 - mu) * S_n / N_l * (p6 - p7) ...
+ phi * p4 - phi * p5 - omega * phi;

dp5 = delta_l * (p5 - p1 - 1);

dp6 = r_n * (p6 - p7);

dp7 = alpha_ln * S_l / N_n * (p1 - p3) ...
+ alpha_ln * (1 - chi) * V_l / N_n * (p2 - p4) ...
+ alpha_nn * S_n / N_n * (p6 - p7) ...
+ phi * p7 - phi * p8;

dp8 = delta_n * (p8 - p6);

pc = pc + Db(j) * [dp1; dp2; dp3; dp4; dp5; dp6; dp7; dp8];
end
Pback(k+1, :) = pc';
end
P = flipud(Pback);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [inc_layer, inc_nonlayer] = compute_incidence(Y, bl_n, bn_n, Iw_n, chi, mu, ...
N_l, N_n, Nwbar, alpha_ll, alpha_ln, alpha_nl, alpha_nn)
S_l = Y(:, 1);
V_l = Y(:, 2);
I_l = Y(:, 3);
J_l = Y(:, 4);
S_n = Y(:, 6);
I_n = Y(:, 7);

inc_layer = bl_n .* S_l .* Iw_n ./ Nwbar ...
+ alpha_ll .* S_l .* I_l ./ N_l ...
+ alpha_ll .* (1 - mu) .* S_l .* J_l ./ N_l ...
+ alpha_ln .* S_l .* I_n ./ N_n ...
+ bl_n .* (1 - chi) .* V_l .* Iw_n ./ Nwbar ...
+ alpha_ll .* (1 - chi) .* V_l .* I_l ./ N_l ...
+ alpha_ll .* (1 - mu) .* (1 - chi) .* V_l .* J_l ./ N_l ...
+ alpha_ln .* (1 - chi) .* V_l .* I_n ./ N_n;

inc_nonlayer = bn_n .* S_n .* Iw_n ./ Nwbar ...
+ alpha_nl .* S_n .* I_l ./ N_l ...
+ alpha_nl .* (1 - mu) .* S_n .* J_l ./ N_l ...
+ alpha_nn .* S_n .* I_n ./ N_n;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Control = g(u_vals, num_control_fun)
switch num_control_fun
case 1
Control = u_vals ./ (1 - u_vals);
case 2
Control = 2 .* u_vals ./ (1 - u_vals.^2);
case 3
Control = -log(1 - u_vals) + u_vals ./ (1 - u_vals);
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function L = leg_basis(m, t, a, b)
t = t(:)';
x = (2 .* t - a - b) ./ (b - a);
L = zeros(m, numel(t));
L(1, :) = ones(size(t));
L(2, :) = x;
for k = 2:m-1
L(k+1, :) = ((2 * (k - 1) + 1) .* x .* L(k, :) - (k - 1) .* L(k-1, :)) ./ k;
end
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
function [T, D, K] = forward_grid(tau, dt_euler)
n = numel(tau);
T = zeros(0, 1);
D = zeros(0, 1);
K = zeros(n-1, 2);
s = 0;
for k = 1:n-1
t_current = tau(k);
K(k, 1) = s + 1;
while t_current < tau(k+1)
dt = min(dt_euler, tau(k+1) - t_current);
s = s + 1;
T(s, 1) = t_current;
D(s, 1) = dt;
t_current = t_current + dt;
end
K(k, 2) = s;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [T, D, K] = backward_grid(tau, dt_euler)
tback = flipud(tau(:));
n = numel(tback);
T = zeros(0, 1);
D = zeros(0, 1);
K = zeros(n-1, 2);
s = 0;
for k = 1:n-1
t_current = tback(k);
K(k, 1) = s + 1;
while t_current > tback(k+1)
dt = -min(dt_euler, t_current - tback(k+1));
s = s + 1;
T(s, 1) = t_current;
D(s, 1) = dt;
t_current = t_current + dt;
end
K(k, 2) = s;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [Data_bird_incidence, Avg_bird_population] = load_bird_case_data(tau_dates)
T = readtable('Poultry by State (formated).xlsx', 'VariableNamingRule', 'preserve');

state = string(T.('State'));
for i = 2:numel(state)
if ismissing(state(i)) || strlength(strtrim(state(i))) == 0
state(i) = state(i - 1);
end
end

confirmed_month = dateshift(T.('Confirmed'), 'start', 'month');
production = lower(string(T.('Production')));
flock_size = T{:, 'Flock Size'};
is_state = strcmpi(strtrim(state), 'California');
is_layer = contains(production, 'egg') & flock_size > 20000;
historical_type_mean = [mean(flock_size(is_state & is_layer)), mean(flock_size(is_state & ~is_layer))];

n_months = numel(tau_dates);
Data_bird_incidence = zeros(n_months, 2);
Avg_bird_population = nan(n_months, 2);

for month_idx = 1:n_months
in_month = is_state & confirmed_month == dateshift(tau_dates(month_idx), 'start', 'month');
for type_idx = 1:2
if type_idx == 1
rows = in_month & is_layer;
else
rows = in_month & ~is_layer;
end
Data_bird_incidence(month_idx, type_idx) = sum(flock_size(rows));
Avg_bird_population(month_idx, type_idx) = mean(flock_size(rows));
end
end

for k = 1:2
missing = isnan(Avg_bird_population(:, k));
Avg_bird_population(missing, k) = historical_type_mean(k);
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function draw_bundles(ax, xs, curves, colors)
light_colors = 0.35 * colors + 0.65;
for i = 1:size(curves{1}, 2)
for s = 1:numel(curves)
plot(ax, xs{s}, curves{s}(:, i), 'Color', light_colors(s, :), 'LineWidth', 0.8);
end
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function control_figure(file, x_plot, u_plot_all, colors, labels, t_start, t_mid, t_end)
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1, 1, 5.4, 5.4]);
ax = gca;
hold(ax, 'on');
num_controls = size(u_plot_all, 2);
idx = 1:4:numel(x_plot);
curves = cell(1, num_controls);
xs = cell(1, num_controls);
for s = 1:num_controls
u_curves = reshape(u_plot_all(:, s, :), numel(x_plot), []);
curves{s} = u_curves(idx, :);
xs{s} = x_plot(idx);
end
draw_bundles(ax, xs, curves, colors);
handles = gobjects(1, num_controls);
for s = 1:num_controls
handles(s) = plot(ax, x_plot, mean(reshape(u_plot_all(:, s, :), numel(x_plot), []), 2), ...
'LineWidth', 3.5, 'Color', colors(s, :));
end
title('$u(t)$', 'Interpreter', 'latex', 'FontSize', 24);
set(ax, 'FontSize', 21, 'TickLabelInterpreter', 'latex', 'Box', 'on', ...
'LineWidth', 1.2, 'Layer', 'top');
ylim([0, min(1, max(u_plot_all(:)) + 0.1)]);
set(ax, 'Units', 'inches', 'Position', [0.75, 0.75, 4.0, 4.0], 'PositionConstraint', 'innerposition');
pbaspect(ax, [1 1 1]);
date_axis(ax, t_start, t_mid, t_end, 20);
legend(handles, labels, 'Location', 'southwest', 'Interpreter', 'latex', ...
'Color', 'none', 'FontSize', 18, 'Box', 'on');
saveFigurePDF(fig, file);
close(fig);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function matrix_figure(file, Incidence_all, Data_incidence, Data_bird_incidence, Avg_bird_population, ...
x_tau, colors, labels, t_start, t_mid, t_end)
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1, 1, 9.6, 9.0]);
axis_fontsize = 19;
date_fontsize = 18;
legend_fontsize = 16;
title_fontsize = 20;
ylabel_fontsize = 22;
control_marker_sizes = [8, 6, 4];
reported_marker_size = 6;
n_tau = numel(x_tau);
num_controls = size(Incidence_all, 3);
offsets = linspace(-6, 6, num_controls + 1);
titles = {'Layers', 'Non-layers'};
x_positions = [1.0, 5.25];
y_positions = [4.9, 0.65];
for row_idx = 1:2
for flock_idx = 1:2
ax = subplot(2, 2, (row_idx - 1) * 2 + flock_idx);
hold(ax, 'on');
if row_idx == 1
weight = ones(n_tau, 1);
observed_cumulative = cumsum(Data_incidence(:, flock_idx));
marker = 'o';
y_axis_label = 'Cumulative Farm Cases';
else
weight = Avg_bird_population(:, flock_idx);
observed_cumulative = cumsum(Data_bird_incidence(:, flock_idx));
marker = 'd';
y_axis_label = 'Cumulative Bird Cases';
end
curves = cell(1, num_controls);
xs = cell(1, num_controls);
for j = 1:num_controls
curves{j} = cumsum(reshape(Incidence_all(:, flock_idx, j, :), n_tau, []) .* weight, 1);
xs{j} = x_tau + offsets(j);
end
draw_bundles(ax, xs, curves, colors);
handles = plot(ax, x_tau, observed_cumulative, marker, ...
'Color', 'k', 'MarkerFaceColor', 'none', 'MarkerSize', reported_marker_size, 'LineWidth', 1.5);
for j = 1:num_controls
handles(end+1) = plot(ax, xs{j}, round(mean(curves{j}, 2)), marker, ...
'Color', colors(j, :), 'MarkerSize', control_marker_sizes(j), ...
'MarkerFaceColor', colors(j, :), 'MarkerEdgeColor', colors(j, :), 'LineWidth', 1.5);
end
if row_idx == 1
title(titles{flock_idx}, 'Interpreter', 'latex', 'FontSize', title_fontsize);
end
if flock_idx == 1
ylabel(y_axis_label, 'Interpreter', 'latex', 'FontSize', ylabel_fontsize);
end
set(ax, 'FontSize', axis_fontsize, 'TickLabelInterpreter', 'latex', ...
'Box', 'on', 'LineWidth', 1, 'Layer', 'top');
set(ax, 'Units', 'inches', 'Position', [x_positions(flock_idx), y_positions(row_idx), 3.5, 3.5], ...
'PositionConstraint', 'innerposition');
pbaspect(ax, [1 1 1]);
date_axis(ax, t_start, t_mid, t_end, date_fontsize);
if flock_idx == 1
legend(handles, [{'Reported Data'}, labels], 'Location', 'northwest', 'Interpreter', 'latex', ...
'Color', 'none', 'FontSize', legend_fontsize, 'Box', 'on');
end
end
end
saveFigurePDF(fig, file);
close(fig);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function date_axis(ax, t_start, t_mid, t_end, date_fontsize)
xlim(ax, [t_start t_end]);
xticks(ax, [t_start t_mid t_end]);
xticklabels(ax, []);
text(ax, 0, -0.035, datestr(t_start, 'mmm yyyy'), 'Units', 'normalized', ...
'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
'Interpreter', 'latex', 'FontSize', date_fontsize, 'Clipping', 'off');
text(ax, 0.5, -0.035, datestr(t_mid, 'mmm yyyy'), 'Units', 'normalized', ...
'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
'Interpreter', 'latex', 'FontSize', date_fontsize, 'Clipping', 'off');
text(ax, 1, -0.035, datestr(t_end, 'mmm yyyy'), 'Units', 'normalized', ...
'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
'Interpreter', 'latex', 'FontSize', date_fontsize, 'Clipping', 'off');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function saveFigurePDF(fig, file)
fig_size = fig.Position(3:4);
set(fig, 'PaperUnits', 'inches', 'PaperSize', fig_size, 'PaperPositionMode', 'manual', ...
'PaperPosition', [0 0 fig_size]);
print(fig, file, '-dpdf', '-vector');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function value_str = format_value_for_name(value)
value_str = strrep(num2str(value, '%.6g'), '.', 'p');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function str = int_str(x)
str = fliplr(regexprep(fliplr(sprintf('%d', round(x))), '(\d{3})(?=\d)', '$1,'));
end
