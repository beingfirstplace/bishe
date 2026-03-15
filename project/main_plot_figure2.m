%==========================================================================
% 图2：速率 vs 发射功率（RSMA / SDMA / NOMA 三线对比）
% 策略：先诊断 RSMA 是否真正使用了公共流，再绘图
%==========================================================================
clear; clc; close all;

%% -------- 系统参数（强相关场景）--------
Nt          = 4;    % 减少天线数，使系统更"欠定"，干扰更难消除
K           = 3;    % 保持3用户，Nt/K ≈ 1.3，接近欠定
noise_var   = 1;
CRB_th      = 0.5;
kappa       = 0;    % 纯瑞利信道（kappa=0），最大随机性，相关性完全由角度决定
f_c         = 20e9;
altitude_km = 550;
elev_deg    = [45, 50, 55];

rng(2026);

%% -------- 信道生成（极密集角度）--------
% 角度间隔仅 3°，ULA 在此间隔下相关性极高
user_angles = [-3, 0, 3] * pi / 180;

[H, Hk_cov, ~] = channel_model_LEO(Nt, K, user_angles, kappa, f_c, altitude_km, elev_deg);

% 打印信道相关性矩阵
corr_matrix = abs(H' * H);
norms_vec   = sqrt(diag(corr_matrix));
corr_norm   = corr_matrix ./ (norms_vec * norms_vec');
avg_corr    = (sum(corr_norm(:)) - K) / (K*(K-1));
fprintf('====================================\n');
fprintf('平均信道相关性: %.4f\n', avg_corr);
fprintf('（目标 > 0.8，当前场景才能体现 RSMA 优势）\n');
fprintf('====================================\n\n');
disp(corr_norm);

%% -------- 诊断：单点验证 RSMA 是否使用公共流 --------
fprintf('--- 诊断：Pt=25dBW 时 RSMA 公共流使用情况 ---\n');
Pt_test = 10^(25/10);
theta_target = 20 * pi / 180;
a_theta   = exp(1i*pi*(0:Nt-1)'*sin(theta_target));
a_dot     = 1i*pi*(0:Nt-1)'.*cos(theta_target).*a_theta;
A_mat     = a_theta*a_theta'; A_dot_mat = a_dot*a_dot'; A_cross = a_dot*a_theta';

[r_rsma, ~, ~] = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                                  Pt_test, noise_var, CRB_th, 'RSMA');
[r_sdma, ~, ~] = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                                  Pt_test, noise_var, CRB_th, 'SDMA');
fprintf('RSMA = %.4f bps/Hz\n', r_rsma);
fprintf('SDMA = %.4f bps/Hz\n', r_sdma);
fprintf('RSMA 增益 = %.2f%%\n\n', (r_rsma-r_sdma)/max(r_sdma,1e-6)*100);

if r_rsma <= r_sdma * 1.01
    fprintf('⚠ 警告：RSMA 未体现优势，信道相关性可能仍不足\n');
    fprintf('  建议进一步减小角度间隔或降低 Nt\n\n');
else
    fprintf('✓ RSMA 优于 SDMA，参数有效\n\n');
end

%% -------- 扫描发射功率 --------
Pt_dB_list = 15:5:35;
num_Pt     = length(Pt_dB_list);
rate_RSMA  = zeros(num_Pt, 1);
rate_SDMA  = zeros(num_Pt, 1);
rate_NOMA  = zeros(num_Pt, 1);

disp('正在运行完整对比实验...');
for pt_idx = 1:num_Pt
    Pt_linear = 10^(Pt_dB_list(pt_idx)/10);
    fprintf('  [%d/%d] 功率 %d dBW...\n', pt_idx, num_Pt, Pt_dB_list(pt_idx));

    rate_RSMA(pt_idx) = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                                        Pt_linear, noise_var, CRB_th, 'RSMA');
    rate_SDMA(pt_idx) = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                                        Pt_linear, noise_var, CRB_th, 'SDMA');
    rate_NOMA(pt_idx) = solve_SCA_NOMA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                                              Pt_linear, noise_var, CRB_th);
end

rate_RSMA(~isfinite(rate_RSMA)) = 0;
rate_SDMA(~isfinite(rate_SDMA)) = 0;
rate_NOMA(~isfinite(rate_NOMA)) = 0;

%% -------- 打印结果 --------
fprintf('\n%-8s %10s %10s %10s %12s\n','Pt(dBW)','RSMA','SDMA','NOMA','RSMA增益');
fprintf('%s\n', repmat('-',1,55));
for i = 1:num_Pt
    if rate_SDMA(i) > 1e-6
        gain = (rate_RSMA(i)-rate_SDMA(i))/rate_SDMA(i)*100;
    else; gain = 0; end
    fprintf('%-8d %10.4f %10.4f %10.4f %10.2f%%\n', ...
        Pt_dB_list(i), rate_RSMA(i), rate_SDMA(i), rate_NOMA(i), gain);
end

%% -------- 绘图 --------
figure('Color','w','Position',[100,100,720,500]);
plot(Pt_dB_list, rate_RSMA, '-ro',  'LineWidth',2,'MarkerSize',8); hold on;
plot(Pt_dB_list, rate_SDMA, '--bs', 'LineWidth',2,'MarkerSize',8);
plot(Pt_dB_list, rate_NOMA, '-.g^', 'LineWidth',2,'MarkerSize',8);
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman');
% 替换最后的 title 行：
title(sprintf('Rate vs. Transmit Power: RSMA/SDMA/NOMA (N_t=%d, K=%d, CRB_{th}=%.1f)', ...
              Nt, K, CRB_th), 'FontSize', 13);

% 同时替换坐标轴标签：
xlabel('Total Transmit Power (dBW)', 'FontSize', 13);
ylabel('Max-Min Fairness Rate (bps/Hz)', 'FontSize', 13);
legend('RSMA-ISAC', 'SDMA-ISAC', 'NOMA-ISAC', 'Location', 'NorthWest', 'FontSize', 12);