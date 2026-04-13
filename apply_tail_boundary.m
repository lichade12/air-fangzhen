function [p_end, rho_end, u_end] = apply_tail_boundary(bp, p_inner)
% apply_tail_boundary  尾端闭口边界条件
%
% 物理含义：列车管尾端封闭，无穿透流量。
% 注意：此函数为独立调用接口，在当前版本中尾端边界已整合到
%       solve_bp_air_step 内部（使用 Riemann 不变量外推），
%       此函数保留用于调试或单独测试。
%
% 输入:
%   bp       列车管状态结构体
%   p_inner  最靠近尾端的内部节点压力 (Pa)
%
% 输出:
%   p_end    尾端压力 (Pa)
%   rho_end  尾端密度 (kg/m^3)
%   u_end    尾端速度 (m/s)

    u_end   = 0;
    p_end   = p_inner;
    rho_end = p_end / (bp.R * bp.T(end));
end