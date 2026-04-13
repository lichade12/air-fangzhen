clear; clc; close all;

%% ========================================================================
%  第一层：气动管路层 —— 列车管压力传播仿真（MacCormack 格式）
%  ========================================================================
%  修改要点（相对原版）：
%    1. 将显式中心差分改为 MacCormack 两步格式（预测-校正），消除偶偶解耦振荡
%    2. 补充等熵声速关系，使波速正确（约 347 m/s 而非等温的 293 m/s）
%    3. 左端边界用特征兼容条件自洽更新速度
%    4. 时间步由 CFL 条件自适应确定，兼顾稳定性与效率
%    5. 局部阻力只在车辆接头位置施加，而非每个网格点
%    6. 清理重复赋值与冗余代码
%  ========================================================================

%% =========================
%  1. 参数设置
%  ==========================
param.L       = 500;              % 列车管总长度 (m)，短编组验证用
param.Nx      = 501;              % 空间网格点数（dx ≈ 1 m，分辨率更高）
param.p0      = 600e3;            % 初始压力 (Pa)  —— 中国重载列车定压 600 kPa
param.T0      = 300;              % 初始温度 (K)
param.D       = 0.03175;          % 管内径 (m)  1-1/4 in
param.A_pipe  = pi * param.D^2 / 4;  % 截面积 (m^2)
param.lambda  = 0.020;            % 达西沿程摩擦系数
param.R       = 287;              % 空气气体常数 (J/(kg·K))
param.k       = 1.4;              % 比热比

% 局部阻力 —— 只在车辆接头位置施加
param.L_car       = 15.24;        % 每辆车长度 (m)
param.K_joint     = 2.75;         % 单车局部阻力系数总和（塞门+软管+三通）

% CFL 参数
param.CFL = 0.5;                  % CFL 安全系数

%% =========================
%  2. 初始化列车管
%  ==========================
bp = init_bp_grid(param);

%% =========================
%  3. 机车端边界命令：常用减压 50 kPa
%  ==========================
cmd.type    = 'service_reduction';
cmd.t_start = 0.5;                % 0.5 s 开始减压
cmd.dp      = 50e3;               % 减压量 50 kPa
cmd.t_ramp  = 3.0;                % 3 s 线性减压（模拟调整阀+中继阀的排风过程）
cmd.p_ref   = param.p0;           % 参考初始压力

%% =========================
%  4. 时间设置
%  ==========================
t_end = 5.0;                      % 仿真总时长 (s)

%% =========================
%  5. 监测点设置
%  ==========================
% 头/中/尾固定监测
idx_head = 1;
idx_mid  = round(bp.Nx / 2);
idx_tail = bp.Nx;

% 局部测点位置 (m) —— 必须在 [0, L] 内
car_pos = [50; 150; 250; 350; 450];
nCar = length(car_pos);

if any(car_pos < 0) || any(car_pos > param.L)
    error('car_pos 中存在超出列车管长度范围 [0, L] 的位置。');
end

% 预分配存储（先按估算最大步数，仿真结束后截断）
Nt_est = round(t_end / (param.CFL * bp.dx / 400)) + 1000;

p_hist_head = zeros(Nt_est, 1);
p_hist_mid  = zeros(Nt_est, 1);
p_hist_tail = zeros(Nt_est, 1);
t_hist      = zeros(Nt_est, 1);
p_local_hist = zeros(Nt_est, nCar);

%% =========================
%  6. 主循环（自适应时间步）
%  ==========================
t = 0;
n = 0;

fprintf('开始仿真 ...\n');

while t < t_end
    n = n + 1;
    
    % --- 自适应时间步 ---
    a_max = max(bp.a);
    u_max = max(abs(bp.u));
    dt = param.CFL * bp.dx / (a_max + u_max + 1e-10);
    
    % 不超过剩余时间
    if t + dt > t_end
        dt = t_end - t;
    end
    
    % --- 机车端边界压力 ---
    p_left = apply_loco_boundary(t, cmd);
    
    % --- 推进一步（MacCormack） ---
    bp = solve_bp_air_step(bp, dt, p_left);
    
    t = t + dt;
    
    % --- 稳定性检查 ---
    if any(isnan(bp.p)) || any(isnan(bp.rho)) || any(isnan(bp.u))
        error('第 %d 步 (t=%.6f s) 出现 NaN，数值发散。', n, t);
    end
    if any(bp.p <= 0)
        error('第 %d 步 (t=%.6f s) 出现非物理负压或零压。', n, t);
    end
    
    % --- 记录 ---
    if n > Nt_est
        % 动态扩展（不太可能触发）
        Nt_est = Nt_est + 5000;
        p_hist_head(end+1:Nt_est) = 0;
        p_hist_mid(end+1:Nt_est)  = 0;
        p_hist_tail(end+1:Nt_est) = 0;
        t_hist(end+1:Nt_est)      = 0;
        p_local_hist(end+1:Nt_est, :) = 0;
    end
    
    p_hist_head(n) = bp.p(idx_head);
    p_hist_mid(n)  = bp.p(idx_mid);
    p_hist_tail(n) = bp.p(idx_tail);
    t_hist(n)      = t;
    
    % 提取局部压力
    p_local_hist(n, :) = extract_local_bp_pressure(bp, car_pos);
    
    % 每 500 步打印一次进度
    if mod(n, 500) == 0
        fprintf('  t = %.4f s, 步数 = %d, dt = %.6f s, p_head = %.1f kPa, p_tail = %.1f kPa\n', ...
            t, n, dt, bp.p(1)/1e3, bp.p(end)/1e3);
    end
end

% 截断多余存储
p_hist_head = p_hist_head(1:n);
p_hist_mid  = p_hist_mid(1:n);
p_hist_tail = p_hist_tail(1:n);
t_hist      = t_hist(1:n);
p_local_hist = p_local_hist(1:n, :);

fprintf('仿真结束。总步数 = %d\n\n', n);

%% =========================
%  7. 绘图1：头/中/尾压力传播
%  ==========================
figure('Position', [100 100 800 500]);
plot(t_hist, p_hist_head/1e3, 'r',  'LineWidth', 1.5); hold on;
plot(t_hist, p_hist_mid /1e3, 'b',  'LineWidth', 1.5);
plot(t_hist, p_hist_tail/1e3, 'k',  'LineWidth', 1.5);
grid on;
xlabel('时间 / s');
ylabel('列车管压力 / kPa');
legend('头部 (0 m)', sprintf('中部 (%d m)', round(bp.x(idx_mid))), ...
       sprintf('尾部 (%d m)', round(param.L)), 'Location', 'southwest');
title(sprintf('列车管压力传播（MacCormack, L=%dm, 减压%dkPa）', ...
    round(param.L), round(cmd.dp/1e3)));

%% =========================
%  8. 绘图2：局部位置压力
%  ==========================
figure('Position', [150 150 800 500]);
colors = lines(nCar);
for j = 1:nCar
    plot(t_hist, p_local_hist(:,j)/1e3, 'LineWidth', 1.3, 'Color', colors(j,:));
    hold on;
end
grid on;
xlabel('时间 / s');
ylabel('局部列车管压力 / kPa');
leg_str = cell(nCar, 1);
for j = 1:nCar
    leg_str{j} = sprintf('车位 %.0f m', car_pos(j));
end
legend(leg_str, 'Location', 'southwest');
title('各车辆位置局部压力输出');

%% =========================
%  9. 绘图3：某一时刻的空间压力分布
%  ==========================
figure('Position', [200 200 800 400]);
plot(bp.x, bp.p/1e3, 'b-', 'LineWidth', 1.5);
grid on;
xlabel('列车管位置 / m');
ylabel('压力 / kPa');
title(sprintf('仿真终止时刻 (t=%.2f s) 的空间压力分布', t));

%% =========================
%  10. 传播到达时间与表观波速
%  ==========================
p_threshold = param.p0 - 1.0e3;   % 下降 1 kPa 作为响应阈值

fprintf('================ 传播到达时间 ================\n');
t_arrive = NaN(nCar, 1);
for j = 1:nCar
    idx_arr = find(p_local_hist(:,j) < p_threshold, 1, 'first');
    if ~isempty(idx_arr)
        t_arrive(j) = t_hist(idx_arr);
        fprintf('  车位 %6.0f m  到达时间: %.4f s\n', car_pos(j), t_arrive(j));
    else
        fprintf('  车位 %6.0f m  在仿真时长内未达到阈值\n', car_pos(j));
    end
end

fprintf('\n================ 表观传播速度 ================\n');
for j = 1:nCar-1
    if ~isnan(t_arrive(j)) && ~isnan(t_arrive(j+1)) && (t_arrive(j+1) > t_arrive(j))
        v_app = (car_pos(j+1) - car_pos(j)) / (t_arrive(j+1) - t_arrive(j));
        fprintf('  %4.0f m -> %4.0f m  表观传播速度: %.1f m/s\n', ...
            car_pos(j), car_pos(j+1), v_app);
    else
        fprintf('  %4.0f m -> %4.0f m  无法计算\n', car_pos(j), car_pos(j+1));
    end
end

% 理论声速参考
a_ref = sqrt(param.k * param.R * param.T0);
fprintf('\n  参考：绝热声速 = %.1f m/s\n', a_ref);

%% =========================
%  11. 传播顺序判断
%  ==========================
fprintf('\n================ 传播顺序判断 ================\n');
if all(~isnan(t_arrive))
    if issorted(t_arrive, 'ascend')
        fprintf('  传播顺序正确：从头部到尾部依次到达\n');
    else
        fprintf('  传播顺序异常，请检查模型\n');
    end
else
    fprintf('  部分测点未达到阈值，无法完整判断\n');
end

fprintf('\n第一层气动管路传播测试完成。\n');