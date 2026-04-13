function p_bp_local = extract_local_bp_pressure(bp, car_pos)
% extract_local_bp_pressure  提取各车辆位置处的局部列车管压力
%
% 修改要点：使用线性插值代替最近邻取值，精度更高。
%
% 输入:
%   bp       列车管状态结构体
%   car_pos  各车辆位置 (m)，列向量或行向量均可
%
% 输出:
%   p_bp_local  对应位置处的压力 (Pa)，行向量

    nCar = length(car_pos);
    p_bp_local = zeros(1, nCar);

    for j = 1:nCar
        % 线性插值
        p_bp_local(j) = interp1(bp.x, bp.p, car_pos(j), 'linear', 'extrap');
    end
end