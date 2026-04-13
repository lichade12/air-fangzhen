function car = update_piston_displacement(car, p_bp_local, dt)
% update_piston_displacement  更新 120 阀主活塞位移（最终版 v5）
%
% ===== 建模策略 =====
% 采用"减压量→目标位移映射 + 一阶动态趋向 + 死区保位"三级机制：
%
%  1. 【目标映射】dp_bp（实时减压量）→ x_target（目标平衡位移）
%     x_target = x_open_AR_BC + (dp_bp/dp_max) × (x_full_AR_BC - x_open_AR_BC)
%     物理含义：减压量越大，活塞平衡位移越大，制动缸最终压力越高
%
%  2. 【一阶动态】活塞以时间常数 tau 趋向 x_target，不冲过头
%     v = (x_target - x_main) / tau
%
%  3. 【死区保位】|x_main - x_target| < epsilon 时，设 car.lap_active=true
%     → compute_orifice_areas 据此关闭制动孔（节制阀逻辑）
%     → 制动缸维持当前压力，产生"保位"状态
%     → 再次减压（x_target增大）时，自动退出保位，制动孔重新打开
%
% ===== 参数说明 =====
%  tau     活塞响应时间常数(s)。值越小响应越快，首车BC建压越快
%          推荐 1.0~1.5s；太小会导致活塞冲过头
%  epsilon 保位死区(mm)。活塞进入此死区即触发保位
%          推荐 0.2~0.4mm

    vp       = car.vp;
    p_atm    = vp.p_atm;
    p0_charge = 600e3;

    tau     = 2.0;    % s，活塞一阶响应时间常数（tau=2.0对应50kPa减压BC≈44kPa，接近论文40kPa）
    epsilon = 0.3;    % mm，保位死区
    dp_max  = 140e3;  % Pa，最大常用减压量

    % =====================================================
    %  1. 目标位移计算
    % =====================================================
    dp_bp = max(p0_charge - p_bp_local, 0);   % 当前减压量

    if dp_bp > 3e3
        % 线性映射：dp→x_target（从制动孔开启点到全开点之间）
        x_target = vp.x_open_AR_BC + ...
                   min(dp_bp / dp_max, 1.0) * (vp.x_full_AR_BC - vp.x_open_AR_BC);
    else
        % 无减压 → 目标回到缓解位（x=0）
        x_target = 0;
    end

    % =====================================================
    %  2. 一阶动态趋向目标（含方向判断）
    % =====================================================
    x_err    = x_target - car.x_main;
    v_piston = x_err / tau;                    % mm/s

    % 速度限制
    v_max    = 12;    % mm/s
    v_piston = max(min(v_piston, v_max), -v_max);

    % 摩擦死区：压差很小时不动
    dp_lower_upper = abs(car.p_AR - p_bp_local);
    if dp_lower_upper * vp.A_main < vp.F_fric_main && abs(x_err) < 0.05
        v_piston = 0;
    end

    % =====================================================
    %  3. 积分位移
    % =====================================================
    x_new = car.x_main + v_piston * dt;
    x_new = max(x_new, 0);
    x_new = min(x_new, vp.x_main_full);

    car.x_main = x_new;
    car.v_main = v_piston;
    car.p_upper = p_bp_local;
    car.p_lower = car.p_AR;

    % =====================================================
    %  4. 保位逻辑（死区触发）
    %     car.lap_active → compute_orifice_areas 据此关闭制动孔
    % =====================================================
    x_err_now = x_target - car.x_main;   % 更新后的误差

    if abs(x_err_now) < epsilon && dp_bp > 3e3
        car.lap_active = true;
    elseif abs(x_err_now) > epsilon * 2.5
        car.lap_active = false;
    end
    if dp_bp < 3e3
        car.lap_active = false;
    end

    % =====================================================
    %  5. 紧急活塞（增加触发阈值防误动作）
    %     - 安定孔均压速率约 25kPa/s（d_Lz=1.6mm），
    %       常用制动最快减压约 17kPa/s，积累dp_em < 80kPa
    %     - 触发阈值 160kPa 远高于常用制动积累值，只有紧急减压才触发
    % =====================================================
    dp_em_trigger = 160e3;   % Pa
    c_visc_em     = 50;      % N/(mm/s)
    dp_em = car.p_EM - p_bp_local;

    if dp_em > dp_em_trigger
        F_drive_em  = dp_em * vp.A_em;
        F_spring_em = vp.F_em_pre + vp.k_em_spr * car.x_em;
        F_net_em    = F_drive_em - F_spring_em;
        v_em = max((F_net_em - vp.F_fric_em) / c_visc_em, 0);
        v_em = min(v_em, v_max);
    elseif dp_em < -20e3
        F_spring_em = vp.F_em_pre + vp.k_em_spr * car.x_em;
        F_net_em    = dp_em * vp.A_em - F_spring_em;
        v_em = min((F_net_em + vp.F_fric_em) / c_visc_em, 0);
        v_em = max(v_em, -v_max);
    else
        v_em = 0;
    end

    x_em_new = max(min(car.x_em + v_em * dt, vp.x_em_th * 1.2), 0);
    car.x_em = x_em_new;
    car.v_em = v_em;

    % =====================================================
    %  6. 阀状态判定
    % =====================================================
    if car.x_em >= vp.x_em_th
        car.state = 'emergency';
    elseif car.lap_active
        car.state = 'lap';
    elseif car.x_main >= vp.x_open_AR_BC && v_piston > 0.3
        car.state = 'braking';
    elseif v_piston < -0.3
        car.state = 'release';
    elseif car.x_main > 0.1
        car.state = 'lap';
    else
        car.state = 'release';
    end

    % =====================================================
    %  7. 加速缓解勾贝
    % =====================================================
    if car.x_main > vp.x_trig_AR_BP && strcmp(car.state, 'braking')
        car.ar_active = true;
    end
    if car.ar_active && (car.p_QR - p_bp_local) < 5e3
        car.ar_active = false;
    end

    % =====================================================
    %  8. 局减勾贝
    % =====================================================
    car.lr_active = (car.x_main >= vp.x_open_BP_LR && ...
                     car.x_main <= vp.x_close_BP_LR);
end