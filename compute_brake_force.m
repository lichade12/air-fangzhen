function F_brake = compute_brake_force(p_BC_Pa, v_train, param_brake)
% compute_brake_force  第三层：制动缸压力 → 车辆空气制动力
%
% 物理模型（技术路线文档公式31）：
%   F_B = phi_k(v) × eta_z × gamma_z × n_z × pi × r_z^2 × p_BC
%
% 其中：
%   phi_k(v) — 闸瓦摩擦系数（速度相关，合成铸铁闸瓦）
%   eta_z    — 基础制动装置传动效率
%   gamma_z  — 制动倍率（杠杆比）
%   n_z      — 制动缸数量
%   r_z      — 制动缸有效半径
%   p_BC     — 制动缸绝压（Pa），需减去大气压得到净推力
%
% 输入:
%   p_BC_Pa      制动缸压力（绝压，Pa）
%   v_train      列车速度（m/s），用于计算摩擦系数
%   param_brake  制动装置参数结构体
%
% 输出:
%   F_brake      车辆空气制动力（N，正值 = 制动方向）

    p_atm = 101325;
    p_BC_gauge = max(p_BC_Pa - p_atm, 0);   % 制动缸表压 (Pa)

    % 制动缸推力
    F_cyl = param_brake.n_z * pi * param_brake.r_z^2 * p_BC_gauge;   % N

    % 闸瓦法向力（考虑传动效率和制动倍率）
    N_pad = param_brake.eta_z * param_brake.gamma_z * F_cyl;   % N

    % 闸瓦摩擦系数（速度相关）
    phi_k = friction_coeff(v_train, param_brake.shoe_type);

    % 空气制动力
    F_brake = phi_k * N_pad;   % N
end


function phi = friction_coeff(v_ms, shoe_type)
% friction_coeff  闸瓦摩擦系数-速度关系
%
% C80 货车合成铸铁闸瓦（高摩合成）的典型关系
% 参考：重载货车制动手册及技术路线文档

    v_kmh = v_ms * 3.6;   % m/s → km/h

    switch lower(shoe_type)
        case 'cast_iron'
            % 铸铁闸瓦：φ = 0.6*(0.6+v/100)/(1+v/100) × (16+v)/(80+v)
            % 来自 UIC 541-4 近似公式
            if v_kmh < 1
                phi = 0.35;
            else
                phi = 0.6 * (0.6 + v_kmh/100) / (1 + v_kmh/100) * ...
                      (16 + v_kmh) / (80 + v_kmh);
            end

        case 'composite'
            % 合成闸瓦（高摩型）：低速摩擦系数高，高速衰减慢
            % 适用于 C80 型货车
            if v_kmh < 1
                phi = 0.38;
            elseif v_kmh <= 120
                % 分段线性近似
                phi = 0.38 - 0.001 * v_kmh;   % 0.38@0km/h → 0.26@120km/h
            else
                phi = 0.26;
            end

        otherwise
            % 默认：常数摩擦系数（简化）
            phi = 0.30;
    end

    % 物理下限
    phi = max(phi, 0.05);
end