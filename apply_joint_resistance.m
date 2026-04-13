function p_down = apply_joint_resistance(p_up, u, rho, K_loss)
% apply_joint_resistance  局部阻力压降模型
%
% 物理含义：气流通过折角塞门、软管连接器、三通接头时，由于
% 流道截面突变和方向改变产生的附加压力损失。
%
% 注意：此函数在当前版本中已整合到 solve_bp_air_step 内部，
%       仅在接头位置（joint_idx）处调用，而非每个网格点。
%       此函数保留用于独立调用或调试。
%
% 压降公式：
%   Δp = 0.5 * K_loss * ρ * u²
%
% 输入:
%   p_up    上游压力 (Pa)
%   u       局部流速 (m/s)
%   rho     局部密度 (kg/m^3)
%   K_loss  局部阻力系数（无量纲）
%
% 输出:
%   p_down  通过接头后的等效下游压力 (Pa)

    dp_loss = 0.5 * K_loss * rho * u^2;
    p_down  = p_up - dp_loss;

    % 防止非物理负压
    p_down = max(p_down, 1e3);
end