clear; clc; close all;

%% ========================================================================
%  第一层 + 第二层联合仿真
%  气动管路层（MacCormack） + 阀与腔室层（120 分配阀）
%  ========================================================================
%  因果链：
%    机车大闸减压指令 → 列车管压力波传播（第一层）
%    → 各车位列车管压力变化 → 120 阀主活塞受力位移
%    → 孔口面积变化 → 副风缸/制动缸/紧急室等腔室质量交换
%    → 制动缸压力建立 + 列车管质量抽取反馈
%  ========================================================================

%% =========================
%  1. 全局参数
%  ==========================
param.L       = 500;              % 列车管总长度 (m)
param.Nx      = 501;              % 空间网格点数
param.p0      = 600e3;            % 初始压力 (Pa)
param.T0      = 300;              % 初始温度 (K)
param.D       = 0.03175;          % 管内径 (m)
param.A_pipe  = pi * param.D^2 / 4;
param.lambda  = 0.020;            % 达西摩擦系数
param.R       = 287;              % 气体常数
param.k       = 1.4;              % 比热比
param.L_car   = 15.24;            % 每辆车长度 (m)
param.K_joint = 2.75;             % 接头局部阻力系数
param.CFL     = 0.5;              % CFL 安全系数

%% =========================
%  2. 编组定义
%  ==========================
%  按 L_car 间隔排列车辆，第一辆车在 L_car 处
nCar = floor(param.L / param.L_car);
car_positions = ((1:nCar)' - 0.5) * param.L_car;  % 各车中心位置 (m)

% 过滤超出管长的车辆
car_positions = car_positions(car_positions <= param.L);
nCar = length(car_positions);

fprintf('编组: %d 辆车, 列车管 %.0f m\n', nCar, param.L);

%% =========================
%  3. 初始化
%  ==========================
% 第一层：列车管
bp = init_bp_grid(param);

% 第二层：120 阀与腔室
cars = init_valve_cars(nCar, car_positions, param);

% 各车辆对应的列车管网格索引
car_grid_idx = zeros(nCar, 1);
for j = 1:nCar
    [~, car_grid_idx(j)] = min(abs(bp.x - car_positions(j)));
end

%% =========================
%  4. 机车端边界命令
%  ==========================
cmd.type    = 'service_reduction';
cmd.t_start = 0.5;
cmd.dp      = 50e3;               % 50 kPa 常用减压
cmd.t_ramp  = 3.0;
cmd.p_ref   = param.p0;

%% =========================
%  5. 时间设置与存储
%  ==========================
t_end = 15.0;                     % 延长仿真时间以观察制动缸完整建压

% 监测车辆索引（首、中、尾）
idx_car_head = 1;
idx_car_mid  = round(nCar / 2);
idx_car_tail = nCar;
monitor_cars = [idx_car_head, idx_car_mid, idx_car_tail];

% 预分配
Nt_est = 20000;
t_hist         = zeros(Nt_est, 1);
p_bp_hist      = zeros(Nt_est, 3);    % 首/中/尾车的列车管压力
p_BC_hist      = zeros(Nt_est, 3);    % 首/中/尾车的制动缸压力
p_AR_hist      = zeros(Nt_est, 3);    % 首/中/尾车的副风缸压力
x_main_hist    = zeros(Nt_est, 3);    % 首/中/尾车的主活塞位移

%% =========================
%  6. 主循环
%  ==========================
t = 0;
n = 0;

fprintf('开始联合仿真 ...\n');

while t < t_end
    n = n + 1;

    % --- 自适应时间步 ---
    a_max = max(bp.a);
    u_max = max(abs(bp.u));
    dt = param.CFL * bp.dx / (a_max + u_max + 1e-10);
    if t + dt > t_end
        dt = t_end - t;
    end

    % --- 机车端边界 ---
    p_left = apply_loco_boundary(t, cmd);

    % --- 第二层：逐车更新阀与腔室 ---
    dm_bp_cars = zeros(nCar, 1);

    for j = 1:nCar
        % 提取该车位的列车管压力
        p_bp_j = bp.p(car_grid_idx(j));

        % 更新主活塞位移
        cars(j) = update_piston_displacement(cars(j), p_bp_j, dt);

        % 更新腔室质量交换与压力
        cars(j) = update_chambers(cars(j), p_bp_j, dt);

        % 收集该车对列车管的净质量抽取率
        dm_bp_cars(j) = cars(j).dm_bp;
    end

    % --- 第一层：列车管气动推进（带源项耦合） ---
    bp = solve_bp_air_step_coupled(bp, dt, p_left, dm_bp_cars, car_grid_idx);

    t = t + dt;

    % --- 稳定性检查 ---
    if any(isnan(bp.p)) || any(isnan(bp.rho))
        error('第 %d 步 (t=%.4f s) 出现 NaN', n, t);
    end

    % --- 记录 ---
    if n > Nt_est
        Nt_est = Nt_est + 5000;
        t_hist(end+1:Nt_est)         = 0;
        p_bp_hist(end+1:Nt_est, :)   = 0;
        p_BC_hist(end+1:Nt_est, :)   = 0;
        p_AR_hist(end+1:Nt_est, :)   = 0;
        x_main_hist(end+1:Nt_est, :) = 0;
    end

    t_hist(n) = t;
    for jj = 1:3
        ci = monitor_cars(jj);
        p_bp_hist(n, jj)   = bp.p(car_grid_idx(ci));
        p_BC_hist(n, jj)   = cars(ci).p_BC;
        p_AR_hist(n, jj)   = cars(ci).p_AR;
        x_main_hist(n, jj) = cars(ci).x_main;
    end

    % 进度报告
    if mod(n, 1000) == 0
        p_atm = 101325;
        fprintf('  t=%.2f s, n=%d, dt=%.5f s, p_BC(首)=%.1f kPa, p_BC(尾)=%.1f kPa\n', ...
            t, n, dt, (cars(idx_car_head).p_BC - p_atm)/1e3, (cars(idx_car_tail).p_BC - p_atm)/1e3);
    end
end

% 截断
t_hist      = t_hist(1:n);
p_bp_hist   = p_bp_hist(1:n, :);
p_BC_hist   = p_BC_hist(1:n, :);
p_AR_hist   = p_AR_hist(1:n, :);
x_main_hist = x_main_hist(1:n, :);

fprintf('联合仿真结束。总步数 = %d\n\n', n);

%% ========================================================================
%  绘图
%  ========================================================================
car_labels = {sprintf('首车 (%.0fm)', car_positions(idx_car_head)), ...
              sprintf('中车 (%.0fm)', car_positions(idx_car_mid)), ...
              sprintf('尾车 (%.0fm)', car_positions(idx_car_tail))};
colors = {'r', 'b', 'k'};

% --- 图1：列车管压力 ---
figure('Position', [50 500 800 450]);
for jj = 1:3
    plot(t_hist, p_bp_hist(:,jj)/1e3, colors{jj}, 'LineWidth', 1.4); hold on;
end
grid on;
xlabel('时间 / s'); ylabel('列车管压力 / kPa');
legend(car_labels, 'Location', 'southwest');
title('列车管压力（第一层 + 第二层耦合）');

% --- 图2：制动缸压力（表压） ---
p_atm_kPa = 101.325;
figure('Position', [100 400 800 450]);
for jj = 1:3
    plot(t_hist, p_BC_hist(:,jj)/1e3 - p_atm_kPa, colors{jj}, 'LineWidth', 1.4); hold on;
end
grid on;
xlabel('时间 / s'); ylabel('制动缸压力 (表压) / kPa');
legend(car_labels, 'Location', 'northwest');
title('制动缸压力建立过程');

% --- 图3：副风缸压力 ---
figure('Position', [150 300 800 450]);
for jj = 1:3
    plot(t_hist, p_AR_hist(:,jj)/1e3, colors{jj}, 'LineWidth', 1.4); hold on;
end
grid on;
xlabel('时间 / s'); ylabel('副风缸压力 / kPa');
legend(car_labels, 'Location', 'southwest');
title('副风缸压力变化');

% --- 图4：主活塞位移 ---
figure('Position', [200 200 800 450]);
for jj = 1:3
    plot(t_hist, x_main_hist(:,jj), colors{jj}, 'LineWidth', 1.4); hold on;
end
grid on;
xlabel('时间 / s'); ylabel('主活塞位移 / mm');
legend(car_labels, 'Location', 'northwest');
title('120 阀主活塞位移');

% --- 图5：首车综合对比（列车管+制动缸+副风缸） ---
figure('Position', [250 100 900 500]);
yyaxis left;
plot(t_hist, p_bp_hist(:,1)/1e3, 'b-', 'LineWidth', 1.4); hold on;
plot(t_hist, p_AR_hist(:,1)/1e3, 'b--', 'LineWidth', 1.2);
ylabel('列车管 / 副风缸压力 / kPa');
yyaxis right;
plot(t_hist, p_BC_hist(:,1)/1e3 - p_atm_kPa, 'r-', 'LineWidth', 1.4);
ylabel('制动缸压力 (表压) / kPa');
grid on;
xlabel('时间 / s');
legend('列车管', '副风缸', '制动缸', 'Location', 'best');
title(sprintf('首车综合压力曲线 (%.0f m)', car_positions(idx_car_head)));

%% ========================================================================
%  制动波速计算
%  ========================================================================
fprintf('================ 制动波速（制动缸开始起升） ================\n');
BC_threshold = 101325 + 5e3;   % 绝压超过 (大气压+5kPa) 视为开始起升

t_BC_start = NaN(3, 1);
for jj = 1:3
    idx_start = find(p_BC_hist(:,jj) > BC_threshold, 1, 'first');
    if ~isempty(idx_start)
        t_BC_start(jj) = t_hist(idx_start);
        fprintf('  %s  制动缸起升时间: %.3f s\n', car_labels{jj}, t_BC_start(jj));
    else
        fprintf('  %s  制动缸未起升\n', car_labels{jj});
    end
end

if ~isnan(t_BC_start(1)) && ~isnan(t_BC_start(3)) && (t_BC_start(3) > t_BC_start(1))
    v_brake = (car_positions(idx_car_tail) - car_positions(idx_car_head)) / ...
              (t_BC_start(3) - t_BC_start(1));
    fprintf('  首→尾制动波速: %.1f m/s\n', v_brake);
end

fprintf('\n第一层 + 第二层联合仿真完成。\n');