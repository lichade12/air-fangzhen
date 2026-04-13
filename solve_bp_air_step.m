function bp = solve_bp_air_step(bp, dt, p_left)
% solve_bp_air_step  MacCormack 格式推进一个气动时间步
%
% 修改要点（相对原版）：
%   1. 采用 MacCormack 预测-校正两步格式，消除中心差分的偶偶解耦振荡
%   2. 等熵状态方程：p = p0*(rho/rho0)^k，自洽更新 p, T, a
%   3. 左端边界：给定压力 + 特征兼容条件更新速度
%   4. 尾端闭口边界：反射条件（u=0, 外推密度）
%   5. 局部接头阻力只在 joint_idx 处施加
%
% 输入:
%   bp      列车管状态结构体
%   dt      时间步长 (s)
%   p_left  左端边界压力 (Pa)
%
% 输出:
%   bp      更新后的状态结构体

    Nx     = bp.Nx;
    dx     = bp.dx;
    R      = bp.R;
    k      = bp.k;
    D      = bp.D;
    lam    = bp.lambda;
    rho0   = bp.rho0;
    p0_ref = bp.p0;

    % 取出旧值
    rho = bp.rho;
    u   = bp.u;
    p   = bp.p;
    a   = bp.a;
    T   = bp.T;

    % =====================================================
    %  MacCormack 第一步：预测（前向差分）
    % =====================================================
    rho_pred = rho;
    u_pred   = u;

    for i = 2:Nx-1
        % 前向差分
        drhodx = (rho(i+1) - rho(i)) / dx;
        dudx   = (u(i+1)   - u(i))   / dx;
        dpdx   = (p(i+1)   - p(i))   / dx;

        % 摩擦项
        fric = friction_term(u(i), lam, D);

        % 连续方程
        rho_t = -(rho(i) * dudx + u(i) * drhodx);

        % 动量方程
        u_t = -(u(i) * dudx + dpdx / rho(i) + fric);

        % 预测值
        rho_pred(i) = rho(i) + dt * rho_t;
        u_pred(i)   = u(i)   + dt * u_t;

        % 防止非物理负密度
        rho_pred(i) = max(rho_pred(i), 0.1);
    end

    % 预测步的压力和声速（等熵关系）
    p_pred = p0_ref * (rho_pred / rho0).^k;
    a_pred = sqrt(k * p_pred ./ rho_pred);

    % =====================================================
    %  MacCormack 第二步：校正（后向差分）
    % =====================================================
    rho_new = rho;
    u_new   = u;

    for i = 2:Nx-1
        % 后向差分（用预测值）
        drhodx = (rho_pred(i) - rho_pred(i-1)) / dx;
        dudx   = (u_pred(i)   - u_pred(i-1))   / dx;
        dpdx   = (p_pred(i)   - p_pred(i-1))   / dx;

        % 摩擦项（用预测值）
        fric = friction_term(u_pred(i), lam, D);

        % 连续方程
        rho_t = -(rho_pred(i) * dudx + u_pred(i) * drhodx);

        % 动量方程
        u_t = -(u_pred(i) * dudx + dpdx / rho_pred(i) + fric);

        % 校正值 = 0.5*(旧值 + 预测值 + dt*校正导数)
        rho_new(i) = 0.5 * (rho(i) + rho_pred(i) + dt * rho_t);
        u_new(i)   = 0.5 * (u(i)   + u_pred(i)   + dt * u_t);

        % 防止非物理负密度
        rho_new(i) = max(rho_new(i), 0.1);
    end

    % =====================================================
    %  等熵状态方程更新 p, T, a
    % =====================================================
    p_new = p0_ref * (rho_new / rho0).^k;
    T_new = p_new ./ (rho_new * R);
    a_new = sqrt(k * p_new ./ rho_new);

    % =====================================================
    %  左端边界：给定压力 + 特征兼容条件求速度
    % =====================================================
    %  从内部向左传播的 C- 特征 (Riemann 不变量):
    %    J- = u - 2a/(k-1) = const 沿 dx/dt = u - a
    %  因此：
    %    u(1) = J-_inner + 2*a(1)/(k-1)
    %  其中 J-_inner 从第 2 个节点取值
    p_new(1) = p_left;
    rho_new(1) = rho0 * (p_new(1) / p0_ref)^(1/k);
    a_new(1)   = sqrt(k * p_new(1) / rho_new(1));
    T_new(1)   = p_new(1) / (rho_new(1) * R);

    % C- Riemann 不变量从内部节点 2 外推
    J_minus = u_new(2) - 2 * a_new(2) / (k - 1);
    u_new(1) = J_minus + 2 * a_new(1) / (k - 1);

    % =====================================================
    %  尾端闭口边界：u = 0，密度外推
    % =====================================================
    u_new(Nx) = 0;

    % C+ Riemann 不变量从倒数第 2 个节点外推
    %   J+ = u + 2a/(k-1) = const 沿 dx/dt = u + a
    J_plus = u_new(Nx-1) + 2 * a_new(Nx-1) / (k - 1);
    a_new(Nx) = (k - 1) / 2 * J_plus;   % 因为 u(Nx) = 0
    % 确保声速合理
    a_new(Nx) = max(a_new(Nx), 100);

    % 从声速反求密度和压力
    %   a^2 = k*p/rho = k*R*T  =>  T = a^2/(k*R)
    T_new(Nx)   = a_new(Nx)^2 / (k * R);
    rho_new(Nx) = rho0 * (a_new(Nx) / sqrt(k * p0_ref / rho0))^(2/(k-1));
    % 等熵关系
    p_new(Nx) = p0_ref * (rho_new(Nx) / rho0)^k;

    % =====================================================
    %  局部接头阻力（只在接头位置施加）
    % =====================================================
    for jj = 1:length(bp.joint_idx)
        idx = bp.joint_idx(jj);
        dp_loss = 0.5 * bp.K_joint * rho_new(idx) * u_new(idx)^2;
        % 阻力使下游压力降低（流动方向为正方向）
        if u_new(idx) > 0 && idx < Nx
            p_new(idx+1) = p_new(idx+1) - dp_loss;
            p_new(idx+1) = max(p_new(idx+1), 1e3);
            rho_new(idx+1) = rho0 * (p_new(idx+1) / p0_ref)^(1/k);
            a_new(idx+1) = sqrt(k * p_new(idx+1) / rho_new(idx+1));
            T_new(idx+1) = p_new(idx+1) / (rho_new(idx+1) * R);
        elseif u_new(idx) < 0 && idx > 1
            p_new(idx-1) = p_new(idx-1) - dp_loss;
            p_new(idx-1) = max(p_new(idx-1), 1e3);
            rho_new(idx-1) = rho0 * (p_new(idx-1) / p0_ref)^(1/k);
            a_new(idx-1) = sqrt(k * p_new(idx-1) / rho_new(idx-1));
            T_new(idx-1) = p_new(idx-1) / (rho_new(idx-1) * R);
        end
    end

    % =====================================================
    %  数值保护
    % =====================================================
    p_new   = max(p_new,   1e3);
    rho_new = max(rho_new, 0.01);
    a_new   = max(a_new,   50);

    % =====================================================
    %  回写
    % =====================================================
    bp.p   = p_new;
    bp.rho = rho_new;
    bp.u   = u_new;
    bp.T   = T_new;
    bp.a   = a_new;
end


% =========================================================
%  辅助函数：摩擦项
% =========================================================
function f = friction_term(u_val, lambda, D)
% 达西-魏斯巴赫壁面摩擦力（单位质量）
%   F_fric = (4*lambda/D) * (u^2/2) * sign(u)
    f = (4 * lambda / D) * (u_val^2 / 2) * sign_safe(u_val);
end

function s = sign_safe(x)
    if x > 0
        s = 1;
    elseif x < 0
        s = -1;
    else
        s = 0;
    end
end