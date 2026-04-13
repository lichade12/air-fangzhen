function bp = init_bp_grid(param)
% init_bp_grid  初始化列车管网格与状态
%
% 修改要点：
%   1. 增加声速场 a 的初始化（等熵声速 a = sqrt(k*R*T)）
%   2. 增加接头位置索引 joint_idx，用于局部阻力只在接头处施加
%   3. 保存 k, rho0, p0 供等熵状态方程使用
%
% 输入:
%   param.L         列车管总长度 (m)
%   param.Nx        空间网格点数
%   param.p0        初始压力 (Pa)
%   param.T0        初始温度 (K)
%   param.D         管径 (m)
%   param.A_pipe    管截面积 (m^2)
%   param.lambda    沿程摩擦系数
%   param.R         气体常数
%   param.k         比热比
%   param.L_car     每辆车长度 (m)
%   param.K_joint   接头局部阻力系数
%
% 输出:
%   bp              列车管状态结构体

    bp.Nx = param.Nx;
    bp.x  = linspace(0, param.L, param.Nx)';
    bp.dx = bp.x(2) - bp.x(1);

    % 初始状态（均匀静止充风）
    bp.p   = param.p0 * ones(bp.Nx, 1);          % 压力 (Pa)
    bp.T   = param.T0 * ones(bp.Nx, 1);          % 温度 (K)
    bp.rho = bp.p ./ (param.R * bp.T);           % 密度 (kg/m^3)
    bp.u   = zeros(bp.Nx, 1);                    % 速度 (m/s)

    % 等熵声速
    bp.a   = sqrt(param.k * param.R * bp.T);     % 声速 (m/s)

    % 管路参数
    bp.D      = param.D;
    bp.A_pipe = param.A_pipe;
    bp.lambda = param.lambda;
    bp.R      = param.R;
    bp.k      = param.k;

    % 初始参考状态（等熵关系用）
    bp.rho0 = bp.rho(1);
    bp.p0   = param.p0;
    bp.T0   = param.T0;

    % ===== 接头位置索引 =====
    % 每隔 L_car 一个接头，局部阻力只在这些网格点施加
    bp.K_joint = param.K_joint;
    joint_positions = param.L_car : param.L_car : param.L;
    bp.joint_idx = zeros(length(joint_positions), 1);
    for jj = 1:length(joint_positions)
        [~, bp.joint_idx(jj)] = min(abs(bp.x - joint_positions(jj)));
    end
    % 去重并排除边界点
    bp.joint_idx = unique(bp.joint_idx);
    bp.joint_idx(bp.joint_idx <= 1)      = [];
    bp.joint_idx(bp.joint_idx >= bp.Nx)  = [];

    fprintf('列车管初始化完成: L=%.1f m, Nx=%d, dx=%.3f m, 接头数=%d\n', ...
        param.L, bp.Nx, bp.dx, length(bp.joint_idx));
    fprintf('  初始压力=%.1f kPa, 声速=%.1f m/s\n', param.p0/1e3, bp.a(1));
end