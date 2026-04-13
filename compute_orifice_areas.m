function areas = compute_orifice_areas(x_main, x_em, car, vp)
% compute_orifice_areas  根据主活塞位移计算各孔口面积（最终版 v3）
%
% 配合 update_piston_displacement v5 使用：
%  - 常用制动孔（AR_BC）：只看位移，保位时（car.lap_active=true）关闭
%  - 其余孔口逻辑不变

    areas = struct();

    % =====================================================
    %  1. 缓解排气孔（制动缸→大气）
    % =====================================================
    if x_main <= vp.x_open_BC_ATM
        areas.A_BC_ATM = vp.A_BC_ATM_max;
    elseif x_main < vp.x_close_BC_ATM
        areas.A_BC_ATM = vp.A_BC_ATM_max * ...
            (1 - (x_main - vp.x_open_BC_ATM)/(vp.x_close_BC_ATM - vp.x_open_BC_ATM));
    else
        areas.A_BC_ATM = 0;
    end

    % =====================================================
    %  2. 局减孔（列车管→局减室）—— 窗口型
    % =====================================================
    if x_main < vp.x_open_BP_LR
        areas.A_BP_LR = 0;
    elseif x_main <= vp.x_full_BP_LR
        areas.A_BP_LR = vp.A_BP_LR_max * ...
            (x_main - vp.x_open_BP_LR)/(vp.x_full_BP_LR - vp.x_open_BP_LR);
    elseif x_main <= vp.x_close_BP_LR
        areas.A_BP_LR = vp.A_BP_LR_max;
    else
        areas.A_BP_LR = 0;
    end

    % =====================================================
    %  3. 常用制动孔（副风缸→制动缸）
    %     保位时（car.lap_active=true）关闭，实现"节制阀关断"
    % =====================================================
    if x_main < vp.x_open_AR_BC || car.lap_active
        areas.A_AR_BC = 0;
    elseif x_main <= vp.x_full_AR_BC
        areas.A_AR_BC = vp.A_AR_BC_max * ...
            (x_main - vp.x_open_AR_BC)/(vp.x_full_AR_BC - vp.x_open_AR_BC);
    else
        areas.A_AR_BC = vp.A_AR_BC_max;
    end

    % =====================================================
    %  4. 加速缓解孔
    % =====================================================
    if x_main < vp.x_trig_AR_BP && car.ar_active
        areas.A_AR_BP = vp.A_AR_BP_max;
    else
        areas.A_AR_BP = 0;
    end

    % =====================================================
    %  5. 紧急排气孔
    % =====================================================
    if x_em >= vp.x_em_th
        areas.A_BP_ATM = vp.A_BP_ATM_max;
    else
        areas.A_BP_ATM = 0;
    end

    % =====================================================
    %  6. 安定孔 & 泄漏
    % =====================================================
    areas.A_Lz      = vp.A_Lz;
    areas.A_leak_BP = vp.A_leak_BP;
    areas.A_leak_BC = vp.A_leak_BC;

end