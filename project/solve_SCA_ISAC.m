%==========================================================================
% 核心函数：SCA 优化求解器 (最终正确版 v7)
% 修复：删除错误的 c_min_ratio 强制约束，回归 RSMA 理论正确形式
% RSMA 公共流分配量完全由优化器自由决定，强干扰场景下自然体现优势
%==========================================================================
function [final_rate, Rq_out, conv_history] = solve_SCA_ISAC(Nt, K, H, Hk_cov, A_mat, A_dot_mat, A_cross, Pt, noise_var, CRB_th, mode)
    MAX_ITER  = 25;
    tolerance = 1e-3;
    rate_record  = -inf;
    Rq_out       = zeros(Nt, Nt);
    conv_history = nan(MAX_ITER, 1);

    if strcmp(mode, 'RSMA')
        Pc_prev = (Pt/(K+2)) * eye(Nt)/Nt;
        Pr_prev = (Pt/(K+2)) * eye(Nt)/Nt;
        Pk_prev = zeros(Nt, Nt, K);
        for k = 1:K; Pk_prev(:,:,k) = (Pt/(K+2)) * eye(Nt)/Nt; end
    else
        Pc_prev = zeros(Nt, Nt);
        Pr_prev = (Pt/(K+1)) * eye(Nt)/Nt;
        Pk_prev = zeros(Nt, Nt, K);
        for k = 1:K; Pk_prev(:,:,k) = (Pt/(K+1)) * eye(Nt)/Nt; end
    end

    for iter = 1:MAX_ITER
        Ik_prev  = zeros(K, 1);
        Ick_prev = zeros(K, 1);
        for k = 1:K
            Ik_prev(k) = real(trace(Hk_cov(:,:,k)*Pr_prev)) + noise_var;
            for j = 1:K
                if j ~= k
                    Ik_prev(k) = Ik_prev(k) + real(trace(Hk_cov(:,:,k)*Pk_prev(:,:,j)));
                end
            end
            Ick_prev(k) = real(trace(Hk_cov(:,:,k)*Pr_prev)) + noise_var;
            for j = 1:K
                Ick_prev(k) = Ick_prev(k) + real(trace(Hk_cov(:,:,k)*Pk_prev(:,:,j)));
            end
        end

        if strcmp(mode, 'RSMA')
            cvx_begin sdp quiet
                variable Pc(Nt, Nt) hermitian semidefinite
                variable Pr(Nt, Nt) hermitian semidefinite
                variable Pk(Nt, Nt, K) hermitian semidefinite
                variable c_rate(K) nonnegative
                variable t

                maximize t

                subject to
                    total_power = trace(Pc) + trace(Pr);
                    for k = 1:K
                        total_power = total_power + trace(Pk(:,:,k));
                    end
                    total_power <= Pt;

                    for k = 1:K
                        Ik_cvx = real(trace(Hk_cov(:,:,k)*Pr)) + noise_var;
                        for j = 1:K
                            if j ~= k
                                Ik_cvx = Ik_cvx + real(trace(Hk_cov(:,:,k)*Pk(:,:,j)));
                            end
                        end
                        term1_k = -rel_entr(1, Ik_cvx + real(trace(Hk_cov(:,:,k)*Pk(:,:,k)))) / log(2);
                        term2_k = log2(Ik_prev(k)) + (Ik_cvx - Ik_prev(k)) / (Ik_prev(k)*log(2));
                        Rk_SCA  = term1_k - term2_k;
                        c_rate(k) + Rk_SCA >= t;

                        Ick_cvx = real(trace(Hk_cov(:,:,k)*Pr)) + noise_var;
                        for j = 1:K
                            Ick_cvx = Ick_cvx + real(trace(Hk_cov(:,:,k)*Pk(:,:,j)));
                        end
                        term1_ck = -rel_entr(1, Ick_cvx + real(trace(Hk_cov(:,:,k)*Pc))) / log(2);
                        term2_ck = log2(Ick_prev(k)) + (Ick_cvx - Ick_prev(k)) / (Ick_prev(k)*log(2));
                        Rck_SCA  = term1_ck - term2_ck;
                        sum(c_rate) <= Rck_SCA;
                    end

                    Rq = Pc + Pr;
                    for k = 1:K; Rq = Rq + Pk(:,:,k); end
                    M_11 = real(trace(A_dot_mat*Rq)) - (1/CRB_th);
                    M_12 = real(trace(A_cross  *Rq));
                    M_22 = real(trace(A_mat    *Rq));
                    [M_11, M_12; M_12, M_22] >= 0;
            cvx_end

        else
            cvx_begin sdp quiet
                variable Pr(Nt, Nt) hermitian semidefinite
                variable Pk(Nt, Nt, K) hermitian semidefinite
                variable t

                maximize t

                subject to
                    total_power = trace(Pr);
                    for k = 1:K
                        total_power = total_power + trace(Pk(:,:,k));
                    end
                    total_power <= Pt;

                    for k = 1:K
                        Ik_cvx = real(trace(Hk_cov(:,:,k)*Pr)) + noise_var;
                        for j = 1:K
                            if j ~= k
                                Ik_cvx = Ik_cvx + real(trace(Hk_cov(:,:,k)*Pk(:,:,j)));
                            end
                        end
                        term1_k = -rel_entr(1, Ik_cvx + real(trace(Hk_cov(:,:,k)*Pk(:,:,k)))) / log(2);
                        term2_k = log2(Ik_prev(k)) + (Ik_cvx - Ik_prev(k)) / (Ik_prev(k)*log(2));
                        Rk_SCA  = term1_k - term2_k;
                        Rk_SCA >= t;
                    end

                    Rq = Pr;
                    for k = 1:K; Rq = Rq + Pk(:,:,k); end
                    M_11 = real(trace(A_dot_mat*Rq)) - (1/CRB_th);
                    M_12 = real(trace(A_cross  *Rq));
                    M_22 = real(trace(A_mat    *Rq));
                    [M_11, M_12; M_12, M_22] >= 0;
            cvx_end

            Pc     = zeros(Nt, Nt);
            c_rate = zeros(K, 1);
        end

        if strcmp(cvx_status,'Solved') || strcmp(cvx_status,'Inaccurate/Solved')
            conv_history(iter) = t;
            Rq_current = (Pc + Pr);
            for k = 1:K; Rq_current = Rq_current + Pk(:,:,k); end
            Rq_out = (Rq_current + Rq_current') / 2;

            if iter > 1 && t > 0 && abs(t-rate_record)/(abs(rate_record)+1e-10) < tolerance
                conv_history = conv_history(1:iter);
                final_rate = t; return;
            end
            rate_record = t;
            Pc_prev = (Pc+Pc')/2; Pr_prev = (Pr+Pr')/2;
            for k = 1:K; Pk_prev(:,:,k) = (Pk(:,:,k)+Pk(:,:,k)')/2; end
        else
            conv_history = conv_history(1:max(iter-1,1));
            final_rate = max(rate_record, 0); return;
        end
    end
    conv_history = conv_history(~isnan(conv_history));
    final_rate = max(rate_record, 0);
end