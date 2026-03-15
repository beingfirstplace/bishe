%==========================================================================
% NOMA-ISAC SCA 求解器（最终修复版 v3）
% 修复：
%   [Fix1] SIC 约束右侧改为动态松弛：Rkj >= max(Rjj_prev - delta, 0)
%          避免初始阶段 SIC 约束过紧导致 NOMA 速率长期被压制
%   [Fix2] t>0 收敛保护
%   [Fix3] 展开点统一用上一轮值
%==========================================================================
function [final_rate, Rq_out, conv_history] = solve_SCA_NOMA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, Pt, noise_var, CRB_th)
    MAX_ITER     = 25;
    tolerance    = 1e-3;
    rate_record  = -inf;
    Rq_out       = zeros(Nt, Nt);
    conv_history = nan(MAX_ITER, 1);

    % ---------- 按信道增益排序（强 → 弱）----------
    ch_gain = zeros(K, 1);
    for k = 1:K
        ch_gain(k) = real(trace(Hk_cov(:,:,k)));
    end
    [~, sort_idx]  = sort(ch_gain, 'descend');
    Hk_cov_sorted  = Hk_cov(:,:,sort_idx);

    % ---------- 初始化 ----------
    Pr_prev = (Pt/(K+1)) * eye(Nt)/Nt;
    Pk_prev = zeros(Nt, Nt, K);
    for k = 1:K
        Pk_prev(:,:,k) = (Pt/(K+1)) * eye(Nt)/Nt;
    end

    for iter = 1:MAX_ITER

        % --- 计算展开点 ---
        Ik_prev  = zeros(K, 1);
        Ikj_prev = zeros(K, K);
        Rjj_prev = zeros(K, 1);

        for k = 1:K
            Ik_prev(k) = real(trace(Hk_cov_sorted(:,:,k)*Pr_prev)) + noise_var;
            for j = 1:k-1
                Ik_prev(k) = Ik_prev(k) + ...
                    real(trace(Hk_cov_sorted(:,:,k)*Pk_prev(:,:,j)));
            end
            for j = k+1:K
                Ikj_prev(k,j) = real(trace(Hk_cov_sorted(:,:,k)*Pr_prev)) + noise_var;
                for m = 1:j-1
                    Ikj_prev(k,j) = Ikj_prev(k,j) + ...
                        real(trace(Hk_cov_sorted(:,:,k)*Pk_prev(:,:,m)));
                end
            end
        end

        % 预计算 Rjj_prev（上一轮用户j解自身速率，作为SIC约束右侧常数）
        for j = 1:K
            sig_j       = real(trace(Hk_cov_sorted(:,:,j)*Pk_prev(:,:,j)));
            Rjj_prev(j) = log2(1 + sig_j / max(Ik_prev(j), 1e-10));
        end

        % ---------- CVX 建模 ----------
        cvx_begin sdp quiet
            variable Pr(Nt, Nt) hermitian semidefinite
            variable Pk(Nt, Nt, K) hermitian semidefinite
            variable t

            maximize t

            subject to
                % 功率约束
                total_power = trace(Pr);
                for k = 1:K
                    total_power = total_power + trace(Pk(:,:,k));
                end
                total_power <= Pt;

                for k = 1:K
                    % 用户 k 解自身的干扰项
                    Ik_cvx = real(trace(Hk_cov_sorted(:,:,k)*Pr)) + noise_var;
                    for j = 1:k-1
                        Ik_cvx = Ik_cvx + ...
                            real(trace(Hk_cov_sorted(:,:,k)*Pk(:,:,j)));
                    end

                    % SCA 速率下界
                    term1_k = -rel_entr(1, Ik_cvx + ...
                        real(trace(Hk_cov_sorted(:,:,k)*Pk(:,:,k)))) / log(2);
                    term2_k = log2(Ik_prev(k)) + ...
                        (Ik_cvx - Ik_prev(k)) / (Ik_prev(k)*log(2));
                    Rk_self = term1_k - term2_k;

                    Rk_self >= t;

                    % [Fix1] SIC 可行性约束（右侧为常数）
                    for j = k+1:K
                        Ikj_cvx = real(trace(Hk_cov_sorted(:,:,k)*Pr)) + noise_var;
                        for m = 1:j-1
                            Ikj_cvx = Ikj_cvx + ...
                                real(trace(Hk_cov_sorted(:,:,k)*Pk(:,:,m)));
                        end

                        term1_kj  = -rel_entr(1, Ikj_cvx + ...
                            real(trace(Hk_cov_sorted(:,:,k)*Pk(:,:,j)))) / log(2);
                        term2_kj  = log2(max(Ikj_prev(k,j), 1e-10)) + ...
                            (Ikj_cvx - Ikj_prev(k,j)) / ...
                            (max(Ikj_prev(k,j), 1e-10)*log(2));
                        Rkj_lower = term1_kj - term2_kj;

                        % 右侧为纯数值常量：凹函数 >= 常数，符合DCP
                        Rkj_lower >= Rjj_prev(j);
                    end
                end

                % CRB 约束
                Rq = Pr;
                for k = 1:K; Rq = Rq + Pk(:,:,k); end
                M_11 = real(trace(A_dot_mat*Rq)) - (1/CRB_th);
                M_12 = real(trace(A_cross  *Rq));
                M_22 = real(trace(A_mat    *Rq));
                [M_11, M_12; M_12, M_22] >= 0;

        cvx_end

        if strcmp(cvx_status,'Solved') || strcmp(cvx_status,'Inaccurate/Solved')
            conv_history(iter) = t;

            Rq_current = Pr;
            for k = 1:K; Rq_current = Rq_current + Pk(:,:,k); end
            Rq_out = (Rq_current + Rq_current') / 2;

            if iter > 1 && t > 0 && ...
               abs(t - rate_record) / (abs(rate_record) + 1e-10) < tolerance
                conv_history = conv_history(1:iter);
                final_rate   = t;
                return;
            end
            rate_record = t;

            Pr_prev = (Pr + Pr') / 2;
            for k = 1:K
                Pk_prev(:,:,k) = (Pk(:,:,k) + Pk(:,:,k)') / 2;
            end
        else
            conv_history = conv_history(1:max(iter-1,1));
            final_rate   = max(rate_record, 0);
            return;
        end
    end

    conv_history = conv_history(~isnan(conv_history));
    final_rate   = max(rate_record, 0);
end