%==========================================================================
% Fig.5: Impact of Transmit Antenna Number N_t (RSMA / SDMA / NOMA)
% Goal: highlight RSMA advantage in the (near) underdetermined regime (N_t ~ K)
%
% Tweaks (plot cosmetics):
%   [1] Increase y-axis upper limit so curves don't stick to the top.
%   [2] Make the boundary xline(Nt=K) more visible (k-- and thicker).
%==========================================================================
clear; clc; close all;

%% -------- Fixed parameters --------
K           = 3;
noise_var   = 1;
CRB_th      = 0.5;
Pt_dB       = 30;
Pt_linear   = 10^(Pt_dB/10);
kappa       = 0;
f_c         = 20e9;
altitude_km = 550;
elev_deg    = [45, 50, 55];

NUM_MC      = 5;                    % small MC average
user_angles = [-3, 0, 3] * pi / 180;

%% -------- Scan N_t (focus on RSMA-gain region) --------
Nt_list   = [3, 4, 5, 6];
num_Nt    = length(Nt_list);

rate_RSMA = zeros(num_Nt, 1);
rate_SDMA = zeros(num_Nt, 1);
rate_NOMA = zeros(num_Nt, 1);

fprintf('Scanning N_t with %d Monte Carlo runs (K=%d, CRB_th=%.2f, Pt=%d dBW)...\n', ...
        NUM_MC, K, CRB_th, Pt_dB);

for n_idx = 1:num_Nt
    Nt = Nt_list(n_idx);

    if Nt < K
        regime_str = 'underdetermined (N_t < K)';
    elseif Nt == K
        regime_str = 'boundary (N_t = K)';
    else
        regime_str = 'overdetermined (N_t > K)';
    end
    fprintf('  [%d/%d] N_t=%d, %s\n', n_idx, num_Nt, Nt, regime_str);

    % Radar matrices depend on Nt
    theta_target = 20 * pi / 180;
    a_theta      = exp(1i*pi*(0:Nt-1)'*sin(theta_target));
    a_dot        = 1i*pi*(0:Nt-1)'.*cos(theta_target).*a_theta;
    A_mat        = a_theta * a_theta';
    A_dot_mat    = a_dot   * a_dot';
    A_cross      = a_dot   * a_theta';

    mc_RSMA = nan(NUM_MC, 1);
    mc_SDMA = nan(NUM_MC, 1);
    mc_NOMA = nan(NUM_MC, 1);

    for mc = 1:NUM_MC
        rng(2026 + 100*n_idx + mc);

        [H, Hk_cov, ~] = channel_model_LEO(Nt, K, user_angles, kappa, ...
                                           f_c, altitude_km, elev_deg);

        r = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                           Pt_linear, noise_var, CRB_th, 'RSMA');
        s = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                           Pt_linear, noise_var, CRB_th, 'SDMA');
        n = solve_SCA_NOMA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, ...
                                Pt_linear, noise_var, CRB_th);

        if isfinite(r) && r > 0.1; mc_RSMA(mc) = r; end
        if isfinite(s) && s > 0.1; mc_SDMA(mc) = s; end
        if isfinite(n) && n > 0.1; mc_NOMA(mc) = n; end
    end

    rate_RSMA(n_idx) = mean(mc_RSMA(~isnan(mc_RSMA)));
    rate_SDMA(n_idx) = mean(mc_SDMA(~isnan(mc_SDMA)));
    rate_NOMA(n_idx) = mean(mc_NOMA(~isnan(mc_NOMA)));

    fprintf('     → avg: RSMA=%.4f (n=%d), SDMA=%.4f (n=%d), NOMA=%.4f (n=%d)\n', ...
            rate_RSMA(n_idx), sum(~isnan(mc_RSMA)), ...
            rate_SDMA(n_idx), sum(~isnan(mc_SDMA)), ...
            rate_NOMA(n_idx), sum(~isnan(mc_NOMA)));
end

% Safety
rate_RSMA(~isfinite(rate_RSMA)) = 0;
rate_SDMA(~isfinite(rate_SDMA)) = 0;
rate_NOMA(~isfinite(rate_NOMA)) = 0;

%% -------- Print summary --------
fprintf('\n%-4s %-6s %10s %10s %10s %12s\n', ...
        'Nt','Nt/K','RSMA','SDMA','NOMA','RSMA Gain');
fprintf('%s\n', repmat('-', 1, 58));
for i = 1:num_Nt
    if rate_SDMA(i) > 1e-6
        gain = (rate_RSMA(i)-rate_SDMA(i))/rate_SDMA(i)*100;
    else
        gain = 0;
    end
    fprintf('%-4d %-6.2f %10.4f %10.4f %10.4f %11.2f%%\n', ...
            Nt_list(i), Nt_list(i)/K, ...
            rate_RSMA(i), rate_SDMA(i), rate_NOMA(i), gain);
end

%% -------- Plot --------
figure('Color','w','Position',[100, 100, 720, 500]);
plot(Nt_list, rate_RSMA, '-ro',  'LineWidth',2,'MarkerSize',8); hold on;
plot(Nt_list, rate_SDMA, '--bs', 'LineWidth',2,'MarkerSize',8);
plot(Nt_list, rate_NOMA, '-.g^', 'LineWidth',2,'MarkerSize',8);

% [2] Boundary line at Nt=K (make it more visible)
xline(K, 'k--', 'LineWidth', 1.8);

grid on;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman', 'XTick', Nt_list);
xlabel('Number of Transmit Antennas N_t', 'FontSize', 13);
ylabel('Max-Min Fairness Rate (bps/Hz)',  'FontSize', 13);
legend('RSMA-ISAC', 'SDMA-ISAC', 'NOMA-ISAC', 'Location', 'NorthWest', 'FontSize', 12);

% [1] Increase y-axis upper limit (avoid sticking to the top)
ymin = 2;                         % keep lower bound consistent with your plots
ymax = max([rate_RSMA; rate_SDMA; rate_NOMA]) + 0.6;  % add headroom
ylim([ymin, ymax]);

% Put the boundary annotation slightly above the bottom after ylim() is set
ylims = ylim;
text(K + 0.03, ylims(1) + (ylims(2)-ylims(1))*0.12, ...
     {'N_t = K', '(boundary)'}, ...
     'FontSize', 9, 'Color', 'k', 'HorizontalAlignment', 'left');

title(sprintf('Fig.5: Impact of N_t (P_t=%d dBW, K=%d, CRB_{th}=%.1f, %d-MC)', ...
              Pt_dB, K, CRB_th, NUM_MC), 'FontSize', 13);