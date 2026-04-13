function F = coupler_buffer_force(s_mm, v_rel, buf_type, state)
% coupler_buffer_force  车钩/缓冲器非线性滞回力（修正版）
%
% 坐标约定：
%   s_mm > 0  缓冲器压缩（后车追上前车，冲击工况）
%   s_mm = 0  自然长度
%   s_mm < 0  车钩拉伸（前车比后车快，张力工况；下坡制动典型状态）
%
%   v_rel > 0  相对速度（后车逼近前车 = 压缩方向）
%   v_rel < 0  相对速度（后车远离前车 = 回弹/拉伸方向）
%
% 力的输出：
%   F > 0  推力（作用于前车 = 向前推；作用于后车 = 向后推）
%   F < 0  拉力（张力）
%
% 物理组成：
%   压缩区（s>0）：游隙 + 缓冲器弹簧（MT2/HM2滞回）+ 线性阻尼
%   拉伸区（s<0）：车钩杆等效弹簧（k_coup=5MN/m）+ 线性阻尼
%
% 修正说明（v2）：
%   - 将车钩拉伸刚度从 50 MN/m 降至 5 MN/m（原值太大，把全列锁成刚体）
%   - 增加线性阻尼（临界阻尼10%，约100kN·s/m）
%   - 压缩区增加游隙（±30mm，每端），超出游隙才接触缓冲器

    % ===== 基本参数 =====
    slack_mm  = 30;         % mm，单侧机械游隙（车钩自由间隙）
    k_coup    = 5e6;        % N/m，车钩拉伸等效刚度（弹性车钩杆）
    c_damp    = 100e3;      % N·s/m，线性阻尼（临界阻尼的约10%）

    F = 0;

    % ===== 拉伸区（车钩张力）=====
    if s_mm <= 0
        % 车钩拉伸：线性弹簧 + 阻尼
        s_m = s_mm * 1e-3;   % mm → m
        F_spring = k_coup * s_m;      % N，负值（拉力）
        F_damp   = c_damp * v_rel;    % N，阻尼
        F = F_spring + F_damp;
        return;
    end

    % ===== 压缩区 =====
    % 游隙内：只有阻尼，无弹性力
    if s_mm <= slack_mm
        F = c_damp * v_rel;   % 只有阻尼（防止穿透）
        F = max(F, 0);         % 游隙内只能压不能拉
        return;
    end

    % 超出游隙：缓冲器弹性力 + 阻尼
    s_buf_mm = s_mm - slack_mm;   % 缓冲器有效压缩量 (mm)

    switch upper(buf_type)
        case 'MT2'
            s_lim = 110;   % mm，最大行程
            s_c = min(s_buf_mm, s_lim);

            % 加载（技术路线文档公式35）：kN单位，转为N
            F_load = (100 + 5*s_c + 0.0012*s_c^3) * 1e3;

            if v_rel >= 0
                F_buf = F_load;
            else
                % 卸载（公式36）
                s_max = max(state.s_max - slack_mm, 1e-6);
                F_lmax = (100 + 5*s_max + 0.0012*s_max^3) * 1e3;
                F_buf = 0.25 * F_lmax * (s_c / max(s_max,1e-6))^1.5;
                F_buf = max(F_buf, 0);
            end

        case 'HM2'
            s_lim = 76;
            s_c = min(s_buf_mm, s_lim);

            F_load = (50 + 10*s_c + 0.0027*s_c^3) * 1e3;

            if v_rel >= 0
                F_buf = F_load;
            else
                s_max = max(state.s_max - slack_mm, 1e-6);
                F_lmax = (50 + 10*s_max + 0.0027*s_max^3) * 1e3;
                F_buf = 0.5 * F_lmax * (s_c / max(s_max,1e-6))^2;
                F_buf = max(F_buf, 0);
            end

        otherwise
            F_buf = 5e6 * s_buf_mm * 1e-3;
    end

    F = F_buf + c_damp * v_rel;
    F = max(F, 0);   % 压缩区合力不能为负
end