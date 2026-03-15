%==========================================================================
% LEO 卫星信道生成函数（最终修复版）
% 核心修复：
%   [Fix1] 归一化策略改为：以所有用户中路径损耗最小者（最强用户）为参考
%          其他用户保留相对路径损耗差异，仅做整体尺度对齐
%          这样既避免了 FSPL 绝对值过大的数值问题，又保留了用户间强弱差异
%          使得 RSMA 的干扰管理优势能够体现
%==========================================================================
function [H, Hk_cov, path_loss_dB] = channel_model_LEO(Nt, K, user_angles, kappa, f_c, altitude_km, elev_deg)

    if nargin < 4 || isempty(kappa);       kappa       = 10;            end
    if nargin < 5 || isempty(f_c);         f_c         = 20e9;          end
    if nargin < 6 || isempty(altitude_km); altitude_km = 550;           end
    if nargin < 7 || isempty(elev_deg);    elev_deg    = 45*ones(1,K);  end

    c        = 3e8;
    lambda   = c / f_c;
    altitude = altitude_km * 1e3;
    Re       = 6371e3;

    H            = zeros(Nt, K);
    Hk_cov       = zeros(Nt, Nt, K);
    path_loss_dB = zeros(1, K);
    PL_linear    = zeros(1, K);   % 各用户线性路径增益

    % --- 第一遍：计算所有用户的路径损耗 ---
    for k = 1:K
        elev_rad         = elev_deg(k) * pi / 180;
        slant_range      = sqrt((Re+altitude)^2 - (Re*cos(elev_rad))^2) ...
                           - Re*sin(elev_rad);
        FSPL_linear      = (4*pi*slant_range/lambda)^2;
        path_loss_dB(k)  = 10*log10(FSPL_linear);
        PL_linear(k)     = 1 / FSPL_linear;
    end

    % [Fix1] 以最强用户（路径损耗最小）为参考做归一化
    %        其他用户保留相对于最强用户的衰减比
    PL_ref = max(PL_linear);          % 最强用户的路径增益
    PL_norm = PL_linear / PL_ref;     % 归一化相对增益，最强用户=1，其他<1

    % --- 第二遍：生成归一化信道 ---
    for k = 1:K
        % ULA 导向向量
        a_user = exp(1i*pi*(0:Nt-1)'*sin(user_angles(k)));

        % ULA sinc 方向图增益
        x = pi * sin(user_angles(k));
        if abs(x) < 1e-8
            beam_gain = 1;
        else
            beam_gain = (sin(x)/x)^2;
        end

        % 莱斯信道
        h_nlos = (randn(Nt,1) + 1i*randn(Nt,1)) / sqrt(2);
        h_raw  = sqrt(beam_gain) * (sqrt(kappa/(kappa+1)) * a_user + ...
                                    sqrt(1/(kappa+1))     * h_nlos);

        % [Fix1] 归一化：最强用户 ||h||²=Nt，其他用户按相对衰减缩放
        %        PL_norm(k) ∈ (0,1]，体现用户间信道强弱差异
        h_k = h_raw / norm(h_raw) * sqrt(Nt * PL_norm(k));

        H(:,k)        = h_k;
        Hk_cov(:,:,k) = h_k * h_k';
    end

    fprintf('  信道归一化增益（相对最强用户）: ');
    fprintf('%.3f  ', PL_norm);
    fprintf('\n');
end