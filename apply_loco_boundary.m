function p_left = apply_loco_boundary(t, cmd)
% apply_loco_boundary  机车端边界压力
%
% 模拟机车自动制动机的排风/充风过程，将手柄指令简化为
% 边界压力的时间函数。后续接入第二层时可替换为调整阀+中继阀模型。
%
% 支持模式:
%   'service_reduction'  —— 常用减压（线性斜坡降压）
%   'release'            —— 缓解充风（线性斜坡升压）
%   'emergency'          —— 紧急制动（快速降至大气压附近）
%
% 输入:
%   t    当前时间 (s)
%   cmd  边界命令结构体
%        .type     模式字符串
%        .t_start  动作开始时间 (s)
%        .t_ramp   斜坡持续时间 (s)
%        .dp       减压量 (Pa)        —— service_reduction 用
%        .p_ref    参考压力 (Pa)       —— service_reduction 用
%        .p_init   初始压力 (Pa)       —— release 用
%        .p_target 目标压力 (Pa)       —— release 用
%
% 输出:
%   p_left  左端边界压力 (Pa)

    switch lower(cmd.type)
        case 'service_reduction'
            if t < cmd.t_start
                p_left = cmd.p_ref;
            elseif t < cmd.t_start + cmd.t_ramp
                alpha = (t - cmd.t_start) / cmd.t_ramp;
                p_left = cmd.p_ref - alpha * cmd.dp;
            else
                p_left = cmd.p_ref - cmd.dp;
            end

        case 'release'
            if t < cmd.t_start
                p_left = cmd.p_init;
            elseif t < cmd.t_start + cmd.t_ramp
                alpha = (t - cmd.t_start) / cmd.t_ramp;
                p_left = cmd.p_init + alpha * (cmd.p_target - cmd.p_init);
            else
                p_left = cmd.p_target;
            end

        case 'emergency'
            p_atm = 101.325e3;  % 大气压 (Pa)
            if t < cmd.t_start
                p_left = cmd.p_ref;
            elseif t < cmd.t_start + cmd.t_ramp
                alpha = (t - cmd.t_start) / cmd.t_ramp;
                p_left = cmd.p_ref - alpha * (cmd.p_ref - p_atm);
            else
                p_left = p_atm;
            end

        otherwise
            error('未知 cmd.type: %s', cmd.type);
    end
end