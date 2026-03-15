%==========================================================================
% 图4：通感一体化波束方向图（使用 LEO 信道 + 真实优化 Rq）
%==========================================================================
clear; clc; close all;

%% -------- 系统参数 --------
Nt          = 12;
K           = 3;
Pt_linear   = 10^(30/10);
noise_var   = 1;
CRB_th      = 0.1;
kappa       = 10;
f_c         = 20e9;
altitude_km = 550;
elev_deg    = [45, 50, 55];

rng(2026);

%% -------- 信道生成 --------
user_angles = [-40, 0, 40] * pi / 180;
[H, Hk_cov, path_loss_dB] = channel_model_LEO(Nt, K, user_angles, ...
                              kappa, f_c, altitude_km, elev_deg);

%% -------- 雷达感知参数 --------
theta_target = 20 * pi / 180;
a_theta      = exp(1i * pi * (0:Nt-1)' * sin(theta_target));
a_dot        = 1i * pi * (0:Nt-1)' .* cos(theta_target) .* a_theta;
A_mat        = a_theta * a_theta';
A_dot_mat    = a_dot   * a_dot';
A_cross      = a_dot   * a_theta';

%% -------- 优化求解 --------
disp('Solving optimal beamforming covariance matrix (RSMA)...');
[opt_rate, Rq_opt] = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                                     Pt_linear, noise_var, CRB_th, 'RSMA');
fprintf('Optimal max-min rate = %.4f bps/Hz\n', opt_rate);
fprintf('trace(Rq) = %.4f  (Pt = %.4f)\n', real(trace(Rq_opt)), Pt_linear);

%% -------- 计算空间谱 --------
angles   = -90:0.5:90;
spectrum = zeros(length(angles), 1);
for i = 1:length(angles)
    a_scan      = exp(1i * pi * (0:Nt-1)' * sin(angles(i) * pi / 180));
    spectrum(i) = real(a_scan' * Rq_opt * a_scan);
end
spectrum    = max(spectrum, 1e-12 * max(spectrum));
spectrum_dB = 10 * log10(spectrum / max(spectrum));

%% -------- 绘图 --------
figure('Color', 'w', 'Position', [100, 100, 720, 500]);
plot(angles, spectrum_dB, 'b-', 'LineWidth', 2); hold on;

target_color = [0.85, 0.1, 0.1];
user_color   = [0.2,  0.2, 0.2];
y_label_pos  = -27;

% 标注线
xline(20,  '--', 'Color', target_color, 'LineWidth', 1.8);
xline(-40, ':',  'Color', user_color,   'LineWidth', 1.5);
xline(0,   ':',  'Color', user_color,   'LineWidth', 1.5);
xline(40,  ':',  'Color', user_color,   'LineWidth', 1.5);

% 全英文标注文字
text(-40, y_label_pos, 'User 1(-40°)', ...
     'Color', user_color,   'FontSize', 10, 'HorizontalAlignment', 'center');
text(0,   y_label_pos, 'User 2(0°)',   ...
     'Color', user_color,   'FontSize', 10, 'HorizontalAlignment', 'center');
text(20,  y_label_pos-2.5, 'Radar(20°)', ...
     'Color', target_color, 'FontSize', 10, 'HorizontalAlignment', 'left');
text(40,  y_label_pos, 'User 3(40°)', ...
     'Color', user_color,   'FontSize', 10, 'HorizontalAlignment', 'center');

grid on;
ylim([-30, 0]);
xlim([-90, 90]);
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');

% 全英文标签和标题
xlabel('Spatial Angle (Degree)',          'FontSize', 13);
ylabel('Normalized Beam Gain (dB)',       'FontSize', 13);
title(sprintf('Fig.4: LEO ISAC Transmit Beampattern (RSMA, N_t=%d, K=%d)', ...
              Nt, K),                     'FontSize', 13);