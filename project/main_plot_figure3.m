%==========================================================================
% 图3：通信-感知权衡曲线
% 更新：横轴归一化为 (1/CRB_th) / (1/CRB_free)，更直观
%==========================================================================
clear; clc; close all;

%% -------- 系统参数 --------
Nt          = 4;
K           = 3;
noise_var   = 1;
Pt_dB       = 30;
Pt_linear   = 10^(Pt_dB/10);
kappa       = 0;
f_c         = 20e9;
altitude_km = 550;
elev_deg    = [45, 50, 55];

rng(2026);

%% -------- 信道生成 --------
user_angles = [-3, 0, 3] * pi / 180;
[H, Hk_cov, ~] = channel_model_LEO(Nt, K, user_angles, kappa, ...
                                     f_c, altitude_km, elev_deg);

%% -------- 雷达感知参数（目标 5°，与用户重叠，制造资源竞争）--------
theta_target = 5 * pi / 180;
a_theta      = exp(1i*pi*(0:Nt-1)'*sin(theta_target));
a_dot        = 1i*pi*(0:Nt-1)'.*cos(theta_target).*a_theta;
A_mat        = a_theta*a_theta';
A_dot_mat    = a_dot*a_dot';
A_cross      = a_dot*a_theta';

%% -------- 诊断：无约束时的实际 CRB --------
fprintf('=== Step1: 诊断无约束时的实际 CRB ===\n');
[rate_free, Rq_free] = solve_SCA_ISAC(Nt, K, H, Hk_cov, ...
    A_mat, A_dot_mat, A_cross, Pt_linear, noise_var, 1e6, 'RSMA');

trA     = real(trace(A_mat     * Rq_free));
trAdot  = real(trace(A_dot_mat * Rq_free));
trAc    = real(trace(A_cross   * Rq_free));
FIM_det = trAdot * trA - trAc^2;

if FIM_det > 1e-10
    CRB_free = trA / FIM_det;
    fprintf('无约束最优速率  = %.4f bps/Hz\n', rate_free);
    fprintf('无约束实际 CRB  = %.6f\n', CRB_free);
    fprintf('对应 1/CRB_free = %.4f\n\n', 1/CRB_free);
else
    CRB_free = 0.1;
    fprintf('警告：FIM 奇异，使用默认 CRB_free=0.1\n\n');
end

%% -------- 确定扫描范围 --------
scale_factors  = [5.0, 3.0, 2.0, 1.5, 1.2, 1.0, 0.8, 0.6, 0.4, 0.25, 0.15, 0.08];
CRB_th_list    = CRB_free * scale_factors;
sensing_metric = 1 ./ CRB_th_list;
num_CRB        = length(CRB_th_list);

% 归一化横轴：以 1/CRB_free 为单位，临界点恰好在 x=1
sensing_metric_norm = sensing_metric * CRB_free;  % 等价于 sensing_metric / (1/CRB_free)

fprintf('=== Step2: CRB_th 扫描范围 ===\n');
fprintf('CRB_free = %.6f\n', CRB_free);
fprintf('CRB_th 列表  : '); fprintf('%.5f  ', CRB_th_list);   fprintf('\n');
fprintf('1/CRB 列表   : '); fprintf('%.4f  ', sensing_metric); fprintf('\n');
fprintf('归一化横轴   : '); fprintf('%.4f  ', sensing_metric_norm); fprintf('\n\n');

%% -------- 扫描求解 --------
rate_RSMA    = zeros(num_CRB, 1);
rate_SDMA    = zeros(num_CRB, 1);
rate_NOMA    = zeros(num_CRB, 1);
crb_actual_R = zeros(num_CRB, 1);

disp('=== Step3: 正在计算通感权衡曲线 ===');
for c_idx = 1:num_CRB
    CRB_th = CRB_th_list(c_idx);
    fprintf('  [%02d/%d] CRB_th=%.5f (归一化x=%.3f)...\n', ...
            c_idx, num_CRB, CRB_th, sensing_metric_norm(c_idx));

    [rate_RSMA(c_idx), Rq_tmp] = solve_SCA_ISAC(Nt, K, H, Hk_cov, ...
        A_mat, A_dot_mat, A_cross, Pt_linear, noise_var, CRB_th, 'RSMA');
    rate_SDMA(c_idx) = solve_SCA_ISAC(Nt, K, H, Hk_cov, ...
        A_mat, A_dot_mat, A_cross, Pt_linear, noise_var, CRB_th, 'SDMA');
    rate_NOMA(c_idx) = solve_SCA_NOMA_ISAC(Nt, K, H, Hk_cov, ...
        A_mat, A_dot_mat, A_cross, Pt_linear, noise_var, CRB_th);

    % 计算实际 CRB，验证约束是否生效
    trA_t  = real(trace(A_mat     * Rq_tmp));
    trAd_t = real(trace(A_dot_mat * Rq_tmp));
    trAc_t = real(trace(A_cross   * Rq_tmp));
    det_t  = trAd_t * trA_t - trAc_t^2;
    if det_t > 1e-10
        crb_actual_R(c_idx) = trA_t / det_t;
    else
        crb_actual_R(c_idx) = inf;
    end

    if isfinite(crb_actual_R(c_idx)) && crb_actual_R(c_idx) <= CRB_th * 1.01
        constraint_state = '紧';
    else
        constraint_state = '松';
    end
    fprintf('       → RSMA=%.4f, 实际CRB=%.5f (约束%s)\n', ...
            rate_RSMA(c_idx), crb_actual_R(c_idx), constraint_state);
end

%% -------- 过滤异常值 --------
rate_RSMA(~isfinite(rate_RSMA)) = 0;
rate_SDMA(~isfinite(rate_SDMA)) = 0;
rate_NOMA(~isfinite(rate_NOMA)) = 0;

%% -------- 打印汇总 --------
fprintf('\n%-8s %-10s %-10s %-10s %-12s %-8s\n', ...
    '归一化x','1/CRB_th','RSMA','SDMA','NOMA','约束');
fprintf('%s\n', repmat('-',1,62));
for i = 1:num_CRB
    if isfinite(crb_actual_R(i)) && crb_actual_R(i) <= CRB_th_list(i)*1.05
        state = '★紧';
    else
        state = '松';
    end
    fprintf('%-8.3f %-10.4f %-10.4f %-10.4f %-12.4f %-8s\n', ...
        sensing_metric_norm(i), sensing_metric(i), ...
        rate_RSMA(i), rate_SDMA(i), rate_NOMA(i), state);
end

%% -------- 绘图 --------
figure('Color','w','Position',[100,100,720,500]);

mask_R = rate_RSMA > 0;
mask_S = rate_SDMA > 0;
mask_N = rate_NOMA > 0;

if any(mask_R)
    plot(sensing_metric_norm(mask_R), rate_RSMA(mask_R), ...
         '-ro','LineWidth',2,'MarkerSize',8); hold on;
end
if any(mask_S)
    plot(sensing_metric_norm(mask_S), rate_SDMA(mask_S), ...
         '--bs','LineWidth',2,'MarkerSize',8);
end
if any(mask_N)
    plot(sensing_metric_norm(mask_N), rate_NOMA(mask_N), ...
         '-.g^','LineWidth',2,'MarkerSize',8);
end

% 临界线在归一化坐标 x=1 处
xline(1.0, 'k--', 'LineWidth', 1.5);
ylims = ylim;
text(0.93, ylims(1)+(ylims(2)-ylims(1))*0.12, ...
     {'← Constraint','   inactive'}, ...
     'FontSize',9,'Color','k','HorizontalAlignment','right');
text(1.07, ylims(1)+(ylims(2)-ylims(1))*0.12, ...
     {'Constraint','active →'}, ...
     'FontSize',9,'Color','k','HorizontalAlignment','left');

grid on;
set(gca,'FontSize',12,'FontName','Times New Roman');
xlabel('Normalized Sensing Requirement  (1/CRB_{th}) / (1/CRB_{free})', 'FontSize',13);
ylabel('Max-Min Fairness Rate (bps/Hz)',   'FontSize',13);
legend('RSMA-ISAC','SDMA-ISAC','NOMA-ISAC', ...
       'Location','NorthEast','FontSize',12);
title(sprintf('Fig.3: C-S Tradeoff (\\theta_{t}=5°, P_t=%ddBW, N_t=%d, K=%d)', ...
              Pt_dB, Nt, K), 'FontSize',13);