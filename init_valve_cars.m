function cars = init_valve_cars(nCar, car_positions, param)
% init_valve_cars  初始化全列车辆的 120 阀与腔室状态（修正版）
%
% 修正说明：
%   1. 将常用制动孔开启阈值 x_open_AR_BC 从 4.5 mm 调整为 3.5 mm
%      原因：50kPa减压对应的活塞平衡位移约 3.5~4 mm，若开启阈值高于此值
%      则活塞受背压限制，永远不能越过阈值，制动缸无法建压。
%      工程依据：120阀设计中，50kPa减压（最小常用减压）应能建立
%      约40~80kPa的制动缸表压，这要求常用制动孔在50kPa对应的活塞
%      位置附近开启。
%   2. 增加 A_BC_back 参数到 vp 结构体，供 update_piston_displacement 使用。
%   3. 微调部分参数使物理一致性更好。

    % ===== 120 阀参数（来自参数总表） =====
    vp = get_valve_params(param);

    % ===== 构建模板结构体（包含全部字段） =====
    T0 = param.T0;
    R  = param.R;

    tpl.pos       = 0;
    tpl.vp        = vp;
    tpl.x_main    = 0;
    tpl.v_main    = 0;
    tpl.state     = 'release';
    tpl.x_em      = 0;
    tpl.v_em      = 0;
    tpl.x_lr      = 0;
    tpl.lr_active = false;
    tpl.x_ar      = 0;
    tpl.ar_active = false;
    tpl.lap_active = false;          % 节制阀保位状态（新增）
    tpl.p_AR      = param.p0;
    tpl.p_BC      = vp.p_atm;                        % 绝压，缓解时 = 大气压
    tpl.p_EM      = param.p0;
    tpl.p_QR      = param.p0;
    tpl.p_upper   = param.p0;
    tpl.p_lower   = param.p0;
    tpl.m_AR      = param.p0 * vp.V_AR    / (R * T0);
    tpl.m_BC      = vp.p_atm * vp.V_BC   / (R * T0); % 绝压对应质量
    tpl.m_EM      = param.p0 * vp.V_EM    / (R * T0);
    tpl.m_QR      = param.p0 * vp.V_QR    / (R * T0);
    tpl.m_upper   = param.p0 * vp.V_upper / (R * T0);
    tpl.m_lower   = param.p0 * vp.V_lower / (R * T0);
    tpl.p_LR      = param.p0;
    tpl.m_LR      = param.p0 * vp.V_LR    / (R * T0);
    tpl.dm_bp     = 0;

    % ===== 用模板复制 nCar 份，再逐车修改位置 =====
    cars = repmat(tpl, nCar, 1);

    for i = 1:nCar
        cars(i).pos = car_positions(i);
    end

    fprintf('120 阀车辆初始化完成: %d 辆车\n', nCar);
end


function vp = get_valve_params(param)
% get_valve_params  120 分配阀参数集合（修正版）
%
% 修正说明：
%   x_open_AR_BC 从 4.5 mm 降至 3.5 mm
%   增加 A_BC_back 制动缸背压面积（20% 主活塞面积）

    % ===== 容积腔 =====
    vp.V_AR    = 59e-3;       % 副风缸 59 L -> m³
    vp.V_BC    = 18e-3;       % 制动缸 18 L -> m³
    vp.V_QR    = 11e-3;       % 加速缓解风缸 11 L -> m³
    vp.V_EM    = 3.5e-3;      % 紧急室 3.5 L -> m³
    vp.V_upper = 525e-6;      % 主阀上腔 525 cm³ -> m³
    vp.V_lower = 1000e-6;     % 主阀下腔 1000 cm³ -> m³
    vp.V_LR    = 135e-6;      % 局减室 135 cm³ -> m³

    % ===== 主活塞 =====
    vp.d_main      = 190;         % 主活塞直径 (mm)
    vp.A_main      = pi/4 * (vp.d_main/1000)^2;  % 有效面积 (m²) ≈ 0.02835 m²
    vp.m_main      = 4.15;        % 组件质量 (kg)
    vp.x_main_full = 11;          % 全制动行程阈值 (mm)
    vp.F_fric_main = 150;         % 主活塞摩擦阻力 (N)
    vp.k_spring_main = 0;
    vp.F_pre_main    = 0;

    % ===== 制动缸背压等效面积（保位负反馈核心参数） =====
    % 物理意义：节制阀/滑阀承受制动缸压力的等效面积
    % 典型值 15%~25% 主活塞面积；此处取 20%
    % 标定方法：使 50kPa减压的制动缸稳态表压落在 40~80kPa 范围内
    vp.A_BC_back = 0.20 * vp.A_main;  % ≈ 56.7 cm²

    % ===== 紧急活塞 =====
    vp.d_em        = 110;         % (mm)
    vp.A_em        = pi/4 * (vp.d_em/1000)^2;    % (m²)
    vp.m_em        = 1.25;        % (kg)
    vp.x_em_th     = 9;           % 紧急制动行程阈值 (mm)
    vp.F_fric_em   = 80;          % (N)
    vp.k_em_spr    = 4.2;         % 紧急弹簧刚度 (N/mm)
    vp.F_em_pre    = 30;          % 紧急弹簧预紧力 (N)

    % ===== 局减勾贝 =====
    vp.d_lr        = 34;
    vp.A_lr        = pi/4 * (vp.d_lr/1000)^2;
    vp.x_lr_max    = 5.5;
    vp.k_lr_spr    = 2.5;
    vp.F_lr_pre    = 22;
    vp.F_fric_lr   = 15;

    % ===== 加速缓解勾贝 =====
    vp.d_ar        = 46;
    vp.A_ar        = pi/4 * (vp.d_ar/1000)^2;
    vp.x_ar_max    = 6.5;
    vp.k_ar_spr    = 1.8;
    vp.F_ar_pre    = 18;
    vp.F_fric_ar   = 20;

    % ===== 紧急二段阀 =====
    vp.d_es2       = 14;
    vp.x_es2_max   = 4.5;
    vp.k_es2_spr   = 12.5;
    vp.F_es2_pre   = 115;
    vp.dp_es2_th   = 0.165e6;

    % ===== 孔口最大面积 (m²) =====
    vp.A_AR_BC_max    = 15.0e-6;   % 副风缸→制动缸（常用制动孔）
    vp.A_BP_LR_max    = 2.8e-6;    % 列车管→局减室
    vp.A_BC_ATM_max   = 70.0e-6;   % 制动缸→大气（缓解排气孔）
    vp.A_AR_BP_max    = 1.8e-6;    % 副风缸→列车管（加速缓解孔）
    vp.A_BP_ATM_max   = 400.0e-6;  % 列车管→大气（紧急排气）
    vp.A_release_valve = 7.06e-6;  % 缓解塞门孔口
    vp.d_Lz            = 1.6;      % 安定孔直径 (mm)，修正：0.8→1.6mm（均压速率从6.4→25kPa/s，防止常用制动误触发紧急活塞)
    vp.A_Lz            = pi/4 * (vp.d_Lz/1000)^2;

    % ===== 位移阈值 (mm) =====
    % 缓解排气孔
    vp.x_open_BC_ATM   = 0;
    vp.x_close_BC_ATM  = 1.5;

    % 局减孔（窗口型）
    vp.x_open_BP_LR    = 1.0;
    vp.x_full_BP_LR    = 2.5;
    vp.x_close_BP_LR   = 3.5;

    % 常用制动孔（修正：从 4.5 mm 降至 3.5 mm）
    % 原值 4.5 mm 高于 50kPa减压平衡位移(~3.9mm)，导致制动缸无法建压。
    % 修正后：50kPa减压时活塞越过阈值，制动缸开始充气，制动缸背压
    % 随即产生负反馈，将活塞稳定在 ~3.8~4.5 mm 附近（保位）。
    vp.x_open_AR_BC    = 3.5;      % 修正：从 4.5 → 3.5 mm
    vp.x_full_AR_BC    = 8.75;

    % 加速缓解判定阈值
    vp.x_trig_AR_BP    = 3.5;

    % ===== 泄漏面积 (m²) =====
    vp.A_leak_BP = 0.275e-6;
    vp.A_leak_BC = 0.075e-6;

    % ===== 大气压 =====
    vp.p_atm = 101325;

    % ===== 支管参数 =====
    vp.L_branch  = 1.5;
    vp.D_branch  = 0.0254;
    vp.A_branch  = pi/4 * vp.D_branch^2;

    % ===== 温度 =====
    vp.T0 = param.T0;
    vp.R  = param.R;
    vp.k  = param.k;
end