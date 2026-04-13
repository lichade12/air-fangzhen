function car = update_chambers(car, p_bp_local, dt)
% update_chambers  更新一辆车的所有容积腔压力
%
% 所有压力统一使用绝对压力 (Pa)

    vp = car.vp;
    R  = vp.R;
    T0 = vp.T0;
    k  = vp.k;
    p_atm = vp.p_atm;

    % ===== 计算孔口面积 =====
    areas = compute_orifice_areas(car.x_main, car.x_em, car, vp);

    % ===== 各通道质量流率 (kg/s) =====

    % 1. 副风缸 → 制动缸（常用制动）
    mdot_AR_BC = orifice_flow(car.p_AR, car.p_BC, areas.A_AR_BC, T0, R, k);

    % 2. 列车管 → 局减室
    mdot_BP_LR = orifice_flow(p_bp_local, car.p_LR, areas.A_BP_LR, T0, R, k);

    % 3. 制动缸 → 大气（缓解排气）
    mdot_BC_ATM = orifice_flow(car.p_BC, p_atm, areas.A_BC_ATM, T0, R, k);

    % 4. 副风缸 → 列车管（加速缓解）
    mdot_AR_BP = orifice_flow(car.p_AR, p_bp_local, areas.A_AR_BP, T0, R, k);

    % 5. 列车管 → 大气（紧急排气）
    mdot_BP_ATM = orifice_flow(p_bp_local, p_atm, areas.A_BP_ATM, T0, R, k);

    % 6. 紧急室 ↔ 列车管（安定孔）
    mdot_EM_BP = orifice_flow(car.p_EM, p_bp_local, areas.A_Lz, T0, R, k);

    % 7. 列车管泄漏
    mdot_leak_BP = orifice_flow(p_bp_local, p_atm, areas.A_leak_BP, T0, R, k);

    % 8. 制动缸泄漏
    mdot_leak_BC = orifice_flow(car.p_BC, p_atm, areas.A_leak_BC, T0, R, k);

    % ===== 质量更新 =====
    car.m_AR = max(car.m_AR + dt * (-mdot_AR_BC - mdot_AR_BP), 1e-10);
    car.m_BC = max(car.m_BC + dt * (mdot_AR_BC - mdot_BC_ATM - mdot_leak_BC), 1e-10);
    car.m_EM = max(car.m_EM + dt * (-mdot_EM_BP), 1e-10);
    car.m_LR = max(car.m_LR + dt * mdot_BP_LR, 1e-10);

    if strcmp(car.state, 'release')
        mdot_QR_charge = orifice_flow(p_bp_local, car.p_QR, vp.A_release_valve, T0, R, k);
        car.m_QR = car.m_QR + dt * mdot_QR_charge;
    end

    % ===== 质量 → 压力（绝压） =====
    car.p_AR = car.m_AR * R * T0 / vp.V_AR;
    car.p_BC = max(car.m_BC * R * T0 / vp.V_BC, p_atm);
    car.p_EM = car.m_EM * R * T0 / vp.V_EM;
    car.p_QR = car.m_QR * R * T0 / vp.V_QR;
    car.p_LR = car.m_LR * R * T0 / vp.V_LR;

    car.p_upper = p_bp_local;
    car.p_lower = car.p_AR;

    % ===== 列车管净质量抽取率 =====
    car.dm_bp = mdot_BP_LR + mdot_BP_ATM + mdot_leak_BP - mdot_AR_BP - mdot_EM_BP;

end


function mdot = orifice_flow(p_up, p_down, A_orifice, T, R, k)

    if A_orifice <= 0 || p_up <= p_down || p_up <= 0
        mdot = 0;
        return;
    end

    C_d = 0.65;
    rho_up = p_up / (R * T);
    r_cr = (2 / (k + 1))^(k / (k - 1));
    r = p_down / p_up;

    if r <= r_cr
        mdot = C_d * A_orifice * p_up * sqrt(rho_up / p_up) * ...
               sqrt(k * (2 / (k + 1))^((k + 1) / (k - 1)));
    else
        mdot = C_d * A_orifice * p_up * sqrt(rho_up / p_up) * ...
               sqrt(2 * k / (k - 1) * (r^(2/k) - r^((k+1)/k)));
    end

    mdot = max(mdot, 0);
end