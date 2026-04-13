function [X_new, V_new, A_new, buf_states_new] = step_longitudinal( ...
    X, V, M_vec, F_brake_all, buf_states, dyn_param, dt)
% step_longitudinal  纵向动力学一步（Verlet积分）（修正版）
%
% 坐标系：
%   列车向 +x 方向运动，车辆编号 1（头部）到 nCar（尾部）
%   X(i) = 第i车相对其初始位置的额外位移（m）
%   初始时所有车以相同速度运动，X(i)=0
%
% 车钩力的正确方向：
%   F_coup(i) = 车辆i与i+1之间车钩力（正=压缩推力，负=拉伸张力）
%   对车辆i：车钩i-1对i的力 = +F_coup(i-1)（向前推，正值时受压）
%            车钩i对i+1的力 = -F_coup(i)  （向前被拉，拉力为负）
%
% 间距变化计算：
%   初始间距 L_car，各车以相同速度出发，X(i)都是额外位移
%   实际间距变化 = X(i+1) - X(i)（后车多走的距离）
%   > 0: 间距增大（前车慢，后车没追上）→ 拉伸，s_compress < 0
%   < 0: 间距缩小（前车慢，后车追上来）→ 压缩，s_compress > 0
%
% 注意：下坡制动（首车先减速）→ 首车 X(1) 小，后车 X(2) 大
%   → X(2)-X(1) > 0 → 间距增大 → 拉伸（车钩张力）
%   这是下坡制动的典型特征！

    nCar = length(M_vec);
    A_new = zeros(nCar, 1);
    buf_states_new = buf_states;

    % =====================================================
    %  1. 计算各相邻车钩力
    % =====================================================
    F_coup = zeros(nCar-1, 1);

    for i = 1:nCar-1
        % 间距变化量（mm）
        % gap_change = X(i+1) - X(i)：后车比前车多走的距离
        % > 0：间距增大（拉伸）
        % < 0：间距缩小（压缩）
        gap_change_m = X(i+1) - X(i);
        s_compress_mm = -gap_change_m * 1000;   % 压缩量，正=压缩

        % 相对速度（后车逼近前车的速度，正=压缩方向）
        v_rel = -(V(i+1) - V(i));   % 后车相对前车速度，逼近为正

        % 车钩/缓冲器力
        F_c = coupler_buffer_force(s_compress_mm, v_rel, dyn_param.buf_type, buf_states(i));
        F_coup(i) = F_c;

        % 更新历史最大压缩量
        if s_compress_mm > buf_states_new(i).s_max
            buf_states_new(i).s_max = s_compress_mm;
        end
        % 缓慢重置（回弹后允许再次压缩）
        if v_rel < 0
            buf_states_new(i).s_max = max(buf_states_new(i).s_max * 0.995, s_compress_mm);
        end
    end

    % =====================================================
    %  2. 各车合力（车钩力 + 制动力 + 运行阻力 + 坡道力）
    % =====================================================
    for i = 1:nCar

        % --- 车钩合力（沿运动方向） ---
        % F_coup(i) > 0（压缩）：前车受向前推力，后车受向后推力
        % F_coup(i) < 0（拉伸）：前车受向后拉力，后车受向前拉力
        F_hook = 0;
        if i > 1
            % 来自后方车钩 i-1（作用在本车尾部）
            % 压缩时：后车推本车，正力（向前）
            % 拉伸时：后车拉本车，负力（向后）
            F_hook = F_hook + F_coup(i-1);
        end
        if i < nCar
            % 来自前方车钩 i（作用在本车头部）
            % 压缩时：本车被前方车钩推着，F_coup>0，但对本车是向后力
            % 拉伸时：本车被前方车钩拉着，F_coup<0，对本车是向前力
            F_hook = F_hook - F_coup(i);
        end

        % --- 运行阻力（戴维斯方程）---
        v_kmh = abs(V(i)) * 3.6;
        f_unit = dyn_param.A + dyn_param.B*v_kmh + dyn_param.C*v_kmh^2;   % N/kN
        F_resist = f_unit * M_vec(i) * 9.81 / 1000;   % N（阻力，正值）
        F_resist = F_resist * sign(V(i));               % 方向与速度相反

        % --- 坡道力（grade: 正值=下坡方向与运行方向一致，推力）---
        % grade单位 ‰，正值=顺坡（助推），负值=逆坡（阻力）
        F_grade = M_vec(i) * 9.81 * dyn_param.grade / 1000;   % N

        % --- 牵引力（制动时为0）---
        F_traction = 0;

        % --- 合力 → 加速度 ---
        F_net = F_hook + F_traction - F_brake_all(i) - F_resist + F_grade;
        A_new(i) = F_net / M_vec(i);
    end

    % =====================================================
    %  3. Verlet 积分
    % =====================================================
    X_new = X + V * dt + 0.5 * A_new * dt^2;
    V_new = V + A_new * dt;
    V_new = max(V_new, 0);   % 不考虑反向（速度≥0）

end