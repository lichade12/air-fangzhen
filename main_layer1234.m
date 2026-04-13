clear; clc; close all;

%% ========================================================================
%  全四层联合仿真
%  第一层：气动管路（MacCormack）
%  第二层：120阀与腔室
%  第三层：制动力换算
%  第四层：纵向动力学（集中质量-车钩缓冲器）
%  ========================================================================

%% =========================
%  1. 全局参数
%  ==========================
param.L       = 500;
param.Nx      = 501;
param.p0      = 600e3;
param.T0      = 300;
param.D       = 0.03175;
param.A_pipe  = pi * param.D^2 / 4;
param.lambda  = 0.020;
param.R       = 287;
param.k       = 1.4;
param.L_car   = 15.24;
param.K_joint = 2.75;
param.CFL     = 0.5;

%% =========================
%  2. 编组定义
%  ==========================
nCar = floor(param.L / param.L_car);
car_positions = ((1:nCar)' - 0.5) * param.L_car;
car_positions = car_positions(car_positions <= param.L);
nCar = length(car_positions);

% 机车位置（头部第1辆）
loco_idx = [1];   % 单机车（可扩展为双机车）

fprintf('编组: %d 辆车（其中 %d 辆机车）, 列车管 %.0f m\n', nCar, length(loco_idx), param.L);

%% =========================
%  3. 初始化气动部分
%  ==========================
bp   = init_bp_grid(param);
cars = init_valve_cars(nCar, car_positions, param);

car_grid_idx = zeros(nCar, 1);
for j = 1:nCar
    [~, car_grid_idx(j)] = min(abs(bp.x - car_positions(j)));
end

%% =========================
%  4. 第三层：基础制动装置参数（C80型货车）
%  ==========================
param_brake.n_z        = 8;        % 制动缸数量（C80每辆8个）
param_brake.r_z        = 0.127;    % 制动缸有效半径 (m)，即 254mm直径/2
param_brake.eta_z      = 0.90;     % 传动效率
param_brake.gamma_z    = 4.0;      % 制动倍率（杠杆比）
param_brake.shoe_type  = 'composite';  % 合成闸瓦

% 机车制动参数（HXD1型，制动力更大）
param_brake_loco       = param_brake;
param_brake_loco.n_z   = 4;        % 机车制动缸数量（简化）
param_brake_loco.r_z   = 0.200;    % 机车制动缸半径更大
param_brake_loco.gamma_z = 6.0;    % 机车制动倍率

%% =========================
%  5. 第四层：纵向动力学参数
%  ==========================
% 车辆质量（C80 重载货车，满载约100t）
M_car  = 100e3;   % kg
M_loco = 150e3;   % kg（HXD1机车）

% 各车质量向量
M_vec = M_car * ones(nCar, 1);
for k = loco_idx
    M_vec(k) = M_loco;
end

% 基本阻力（戴维斯方程简化，单位 N/kN）
% f = A + B*v + C*v^2
dyn_param.A = 0.92;   % N/kN（滚动阻力）
dyn_param.B = 0.0;    % N/(kN·km/h)
dyn_param.C = 0.000125;   % N/(kN·(km/h)^2)

% 坡道阻力（水平线路）
dyn_param.grade = -10.0;   % 下坡 ‰（负号表示向运行方向下坡）

% 缓冲器类型
dyn_param.buf_type = 'MT2';

% 动力学积分步长（比气动步长大10~20倍）
dt_dyn = 0.02;   % s

%% =========================
%  6. 初始化动力学状态
%  ==========================
v0 = 70 / 3.6;   % 初始速度 70 km/h → m/s

% 位移、速度、加速度
X_dyn = zeros(nCar, 1);   % 各车纵向位移（相对初始位置）
V_dyn = v0 * ones(nCar, 1);   % 各车速度（m/s）
A_dyn = zeros(nCar, 1);

% 车钩/缓冲器状态（各车钩 = nCar-1个）
buf_state = struct('s_max', 0);
buf_states = repmat(buf_state, nCar-1, 1);   % 相邻车钩

%% =========================
%  7. 机车端边界命令
%  ==========================
cmd.type    = 'service_reduction';
cmd.t_start = 0.5;
cmd.dp      = 50e3;
cmd.t_ramp  = 3.0;
cmd.p_ref   = param.p0;

%% =========================
%  8. 时间设置与存储
%  ==========================
t_end = 30.0;   % 仿真时间延长以观察纵向动力学

idx_car_head = 1;
idx_car_mid  = round(nCar/2);
idx_car_tail = nCar;
monitor_cars = [idx_car_head, idx_car_mid, idx_car_tail];

Nt_est = 25000;
t_hist       = zeros(Nt_est, 1);
p_bp_hist    = zeros(Nt_est, 3);
p_BC_hist    = zeros(Nt_est, 3);
p_AR_hist    = zeros(Nt_est, 3);
x_main_hist  = zeros(Nt_est, 3);
F_brake_hist = zeros(Nt_est, 3);   % 制动力（N）
V_hist       = zeros(Nt_est, 3);   % 速度（m/s）
Fcoup_hist   = zeros(Nt_est, 2);   % 首车前端、尾车后端车钩力

%% =========================
%  9. 主循环
%  ==========================
t     = 0;
n     = 0;
t_dyn_next = 0;   % 下次动力学积分时刻

fprintf('开始四层联合仿真 ...\n');

while t < t_end
    n = n + 1;

    % --- 气动自适应时间步 ---
    a_max = max(bp.a); u_max = max(abs(bp.u));
    dt = param.CFL * bp.dx / (a_max + u_max + 1e-10);
    if t + dt > t_end; dt = t_end - t; end

    p_left = apply_loco_boundary(t, cmd);

    % --- 第二层：逐车更新阀与腔室 ---
    dm_bp_cars = zeros(nCar, 1);
    for j = 1:nCar
        p_bp_j = bp.p(car_grid_idx(j));
        cars(j) = update_piston_displacement(cars(j), p_bp_j, dt);
        cars(j) = update_chambers(cars(j), p_bp_j, dt);
        dm_bp_cars(j) = cars(j).dm_bp;
    end

    % --- 第一层：列车管推进 ---
    bp = solve_bp_air_step_coupled(bp, dt, p_left, dm_bp_cars, car_grid_idx);

    t = t + dt;

    % --- 第三层：制动力换算 ---
    % （在动力学步之前更新，供动力学使用）
    F_brake_all = zeros(nCar, 1);
    for j = 1:nCar
        is_loco = any(loco_idx == j);
        pb = param_brake;
        if is_loco; pb = param_brake_loco; end
        F_brake_all(j) = compute_brake_force(cars(j).p_BC, V_dyn(j), pb);
    end

    % --- 第四层：纵向动力学（每 dt_dyn 推进一步）---
    if t >= t_dyn_next
        dt_d = dt_dyn;
        if t_dyn_next + dt_dyn > t_end; dt_d = t_end - t_dyn_next; end
        if dt_d > 0
            [X_dyn, V_dyn, A_dyn, buf_states] = step_longitudinal( ...
                X_dyn, V_dyn, M_vec, F_brake_all, buf_states, dyn_param, dt_d);
        end
        t_dyn_next = t_dyn_next + dt_dyn;
    end


    % --- 稳定性检查 ---
    if any(isnan(bp.p)); error('NaN at t=%.4f s', t); end

    % --- 记录 ---
    if n > Nt_est
        Nt_est = Nt_est + 5000;
        t_hist(end+1:Nt_est) = 0;
        p_bp_hist(end+1:Nt_est,:)  = 0; p_BC_hist(end+1:Nt_est,:) = 0;
        p_AR_hist(end+1:Nt_est,:)  = 0; x_main_hist(end+1:Nt_est,:) = 0;
        F_brake_hist(end+1:Nt_est,:) = 0; V_hist(end+1:Nt_est,:) = 0;
        Fcoup_hist(end+1:Nt_est,:) = 0;
    end

    t_hist(n) = t;
    for jj = 1:3
        ci = monitor_cars(jj);
        p_bp_hist(n,jj)   = bp.p(car_grid_idx(ci));
        p_BC_hist(n,jj)   = cars(ci).p_BC;
        p_AR_hist(n,jj)   = cars(ci).p_AR;
        x_main_hist(n,jj) = cars(ci).x_main;
        F_brake_hist(n,jj)= F_brake_all(ci);
        V_hist(n,jj)      = V_dyn(ci);
    end

    % 车钩力记录（1-2号之间 和 (nCar-1)-nCar号之间）
    if nCar >= 2
        % 1-2号之间（首部车钩）
        gap_12 = X_dyn(2) - X_dyn(1);   % 正=拉伸
        s_12 = -gap_12 * 1000;            % 压缩量mm，正=压缩
        v_rel_12 = -(V_dyn(2)-V_dyn(1));
        Fcoup_hist(n,1) = coupler_buffer_force(s_12, v_rel_12, dyn_param.buf_type, buf_states(1));
        % (nCar-1)-nCar号之间（尾部车钩）
        gap_end = X_dyn(nCar) - X_dyn(nCar-1);
        s_end = -gap_end * 1000;
        v_rel_end = -(V_dyn(nCar)-V_dyn(nCar-1));
        Fcoup_hist(n,2) = coupler_buffer_force(s_end, v_rel_end, dyn_param.buf_type, buf_states(nCar-1));
    end

    if mod(n, 2000) == 0
        p_atm_kPa = 101.325;
        fprintf('  t=%.2f s, n=%d, BC(首)=%.1f kPa, V(首)=%.1f km/h, V(尾)=%.1f km/h\n', ...
            t, n, (cars(idx_car_head).p_BC-101325)/1e3, ...
            V_dyn(idx_car_head)*3.6, V_dyn(idx_car_tail)*3.6);
    end
end

% 截断
t_hist       = t_hist(1:n);
p_bp_hist    = p_bp_hist(1:n,:);
p_BC_hist    = p_BC_hist(1:n,:);
p_AR_hist    = p_AR_hist(1:n,:);
x_main_hist  = x_main_hist(1:n,:);
F_brake_hist = F_brake_hist(1:n,:);
V_hist       = V_hist(1:n,:);
Fcoup_hist   = Fcoup_hist(1:n,:);

fprintf('四层联合仿真结束。总步数 = %d\n\n', n);

%% ========================================================================
%  绘图
%  ========================================================================
car_labels = {sprintf('首车(%.0fm)', car_positions(idx_car_head)), ...
              sprintf('中车(%.0fm)', car_positions(idx_car_mid)), ...
              sprintf('尾车(%.0fm)', car_positions(idx_car_tail))};
colors = {'r','b','k'};
p_atm_kPa = 101.325;

% 图1：列车管压力
figure('Position',[50 550 780 400]);
for jj=1:3; plot(t_hist,p_bp_hist(:,jj)/1e3,colors{jj},'LineWidth',1.4); hold on; end
grid on; xlabel('时间 / s'); ylabel('列车管压力 / kPa');
legend(car_labels,'Location','southwest'); title('列车管压力');

% 图2：制动缸压力（表压）
figure('Position',[100 450 780 400]);
for jj=1:3; plot(t_hist,p_BC_hist(:,jj)/1e3-p_atm_kPa,colors{jj},'LineWidth',1.4); hold on; end
grid on; xlabel('时间 / s'); ylabel('制动缸压力(表压) / kPa');
legend(car_labels,'Location','northwest'); title('制动缸压力建立过程');

% 图3：制动力
figure('Position',[150 350 780 400]);
for jj=1:3; plot(t_hist,F_brake_hist(:,jj)/1e3,colors{jj},'LineWidth',1.4); hold on; end
grid on; xlabel('时间 / s'); ylabel('空气制动力 / kN');
legend(car_labels,'Location','northwest'); title('各车空气制动力（第三层）');

% 图4：车辆速度
figure('Position',[200 250 780 400]);
for jj=1:3; plot(t_hist,V_hist(:,jj)*3.6,colors{jj},'LineWidth',1.4); hold on; end
grid on; xlabel('时间 / s'); ylabel('速度 / km/h');
legend(car_labels,'Location','southwest'); title('纵向速度（第四层）');

% 图5：首车综合曲线
figure('Position',[250 150 900 450]);
yyaxis left;
plot(t_hist,p_bp_hist(:,1)/1e3,'b-','LineWidth',1.4); hold on;
plot(t_hist,p_AR_hist(:,1)/1e3,'b--','LineWidth',1.2);
ylabel('列车管/副风缸压力 / kPa');
yyaxis right;
plot(t_hist,p_BC_hist(:,1)/1e3-p_atm_kPa,'r-','LineWidth',1.4); hold on;
plot(t_hist,F_brake_hist(:,1)/1e3,'r--','LineWidth',1.2);
ylabel('制动缸压力(kPa) / 制动力(kN)');
grid on; xlabel('时间 / s');
legend('列车管','副风缸','制动缸(kPa)','制动力(kN)','Location','best');
title(sprintf('首车综合曲线 (%.0fm)', car_positions(idx_car_head)));

%% ========================================================================
%  图6：车钩力（纵向动力学核心输出）
%  ========================================================================
figure('Position',[300 50 780 400]);
plot(t_hist, Fcoup_hist(:,1)/1e3, 'r', 'LineWidth', 1.4); hold on;
plot(t_hist, Fcoup_hist(:,2)/1e3, 'k', 'LineWidth', 1.4);
grid on; xlabel('时间 / s'); ylabel('车钩力 / kN');
legend({'1-2号车钩（首部）', sprintf('%d-%d号车钩（尾部）', nCar-1, nCar)}, 'Location', 'best');
title('纵向车钩力（第四层）');
% 正值=压缩冲击力，负值=拉伸张力

%% ========================================================================
%  统计报告
%  ========================================================================
fprintf('====== 制动性能统计 ======\n');
for jj=1:3
    ci = monitor_cars(jj);
    BC_ss = mean(p_BC_hist(end-100:end,jj))/1e3 - p_atm_kPa;
    FB_ss = mean(F_brake_hist(end-100:end,jj))/1e3;
    fprintf('  %s: BC=%.1f kPa, F_brake=%.1f kN\n', car_labels{jj}, BC_ss, FB_ss);
end

% 制动减速度（全列平均）
V_head_0 = V_hist(1,1);
V_tail_end = V_hist(end,3);
fprintf('\n  初始速度 = %.1f km/h\n', V_head_0*3.6);
fprintf('  仿真结束速度（首车）= %.1f km/h\n', V_hist(end,1)*3.6);