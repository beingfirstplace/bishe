%==========================================================================
% Convergence Plot: SCA Objective Value vs Iteration Index
% Compare convergence speed of RSMA / SDMA / NOMA
%
% Tweaks vs your version:
%   [T1] All-English labels/titles to avoid garbled Chinese text
%   [T2] Force integer x-ticks and align lengths (pad shorter histories)
%   [T3] Add y-axis headroom so curves don't touch the top
%   [T4] Optional: draw markers less frequently when iterations are many
%==========================================================================
clear; clc; close all;

%% -------- System parameters --------
Nt          = 6;
K           = 3;
noise_var   = 1;
CRB_th      = 0.5;
Pt_dB       = 30;
Pt_linear   = 10^(Pt_dB/10);
kappa       = 10;
f_c         = 20e9;
altitude_km = 550;
elev_deg    = [45, 50, 55];

rng(2026);

%% -------- Channel generation --------
user_angles = [-30, 0, 30] * pi / 180;
[H, Hk_cov, ~] = channel_model_LEO(Nt, K, user_angles, kappa, ...
                                   f_c, altitude_km, elev_deg);

%% -------- Radar sensing parameters --------
theta_target = 20 * pi / 180;
a_theta      = exp(1i * pi * (0:Nt-1)' * sin(theta_target));
a_dot        = 1i * pi * (0:Nt-1)' .* cos(theta_target) .* a_theta;
A_mat        = a_theta * a_theta';
A_dot_mat    = a_dot   * a_dot';
A_cross      = a_dot   * a_theta';

%% -------- Run solvers & obtain convergence histories --------
disp('Collecting convergence histories...');
[rate_RSMA, ~, hist_RSMA] = solve_SCA_ISAC(Nt, K, H, Hk_cov, ...
    A_mat, A_dot_mat, A_cross, Pt_linear, noise_var, CRB_th, 'RSMA');
[rate_SDMA, ~, hist_SDMA] = solve_SCA_ISAC(Nt, K, H, Hk_cov, ...
    A_mat, A_dot_mat, A_cross, Pt_linear, noise_var, CRB_th, 'SDMA');
[rate_NOMA, ~, hist_NOMA] = solve_SCA_NOMA_ISAC(Nt, K, H, Hk_cov, ...
    A_mat, A_dot_mat, A_cross, Pt_linear, noise_var, CRB_th);

fprintf('Final RSMA rate: %.4f bps/Hz, iterations = %d\n', rate_RSMA, length(hist_RSMA));
fprintf('Final SDMA rate: %.4f bps/Hz, iterations = %d\n', rate_SDMA, length(hist_SDMA));
fprintf('Final NOMA rate: %.4f bps/Hz, iterations = %d\n', rate_NOMA, length(hist_NOMA));

%% -------- Align history lengths (pad shorter ones) --------
hist_RSMA = hist_RSMA(:);
hist_SDMA = hist_SDMA(:);
hist_NOMA = hist_NOMA(:);

max_iter = max([length(hist_RSMA), length(hist_SDMA), length(hist_NOMA)]);

if length(hist_RSMA) < max_iter
    hist_RSMA = [hist_RSMA; hist_RSMA(end) * ones(max_iter - length(hist_RSMA), 1)];
end
if length(hist_SDMA) < max_iter
    hist_SDMA = [hist_SDMA; hist_SDMA(end) * ones(max_iter - length(hist_SDMA), 1)];
end
if length(hist_NOMA) < max_iter
    hist_NOMA = [hist_NOMA; hist_NOMA(end) * ones(max_iter - length(hist_NOMA), 1)];
end

iters = 1:max_iter;

%% -------- Plot --------
figure('Color', 'w', 'Position', [100, 100, 720, 500]);

% [T4] marker spacing (if max_iter is large, reduce marker density)
if max_iter > 15
    mk = 3;  % show marker every 3 iterations
else
    mk = 1;
end

plot(iters, hist_RSMA, '-r', 'LineWidth', 2); hold on;
plot(iters, hist_SDMA, '--b', 'LineWidth', 2);
plot(iters, hist_NOMA, '-.g', 'LineWidth', 2);

% add markers with controlled density
plot(iters(1:mk:end), hist_RSMA(1:mk:end), 'ro', 'MarkerSize', 7, 'LineWidth', 1.5);
plot(iters(1:mk:end), hist_SDMA(1:mk:end), 'bs', 'MarkerSize', 7, 'LineWidth', 1.5);
plot(iters(1:mk:end), hist_NOMA(1:mk:end), 'g^', 'MarkerSize', 7, 'LineWidth', 1.5);

grid on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'XTick', iters);          % [T2] integer ticks only
xlim([1, max_iter]);

% [T3] y-axis headroom
y_all = [hist_RSMA; hist_SDMA; hist_NOMA];
ymin = max(0, min(y_all) - 0.3);
ymax = max(y_all) + 0.3;
ylim([ymin, ymax]);

xlabel('SCA Iteration', 'FontSize', 13);   % [T1] English
ylabel('Objective Value (Max-Min Rate) [bps/Hz]', 'FontSize', 13);

legend('RSMA-ISAC', 'SDMA-ISAC', 'NOMA-ISAC', ...
       'Location', 'SouthEast', 'FontSize', 12);

title(sprintf('SCA Convergence (P_t=%d dBW, N_t=%d, K=%d, CRB_{th}=%.1f)', ...
              Pt_dB, Nt, K, CRB_th), 'FontSize', 13);