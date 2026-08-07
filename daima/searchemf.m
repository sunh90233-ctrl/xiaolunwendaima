function [time_probe, EMF_probe] = searchemf( ...
    Bzr_matrix, theta_airgap, rotor_angle, speed_rpm, p, lef, Rs, alphad)
%CALCULATE_PROBE_EMF 计算探测线圈反电动势并保存为CSV。
%
% 调用格式：
%   [time_probe, EMF_probe] = calculate_probe_emf( ...
%       Bzr_matrix, theta_airgap, rotor_angle, ...
%       speed_rpm, p, lef, Rs, alphad);
%
% 输入：
%   Bzr_matrix   每个转子位置对应的径向气隙磁密，行数=转子位置数
%   theta_airgap 气隙磁密的空间机械角坐标，rad
%   rotor_angle  转子机械位置，rad，应覆盖完整0~2*pi周期
%   speed_rpm    转速，r/min
%   p            极对数
%   lef          电机轴向有效长度，m
%   Rs           定子内圆半径，m
%   alphad       局部失磁机械角，deg，仅用于CSV文件命名
%
% 输出：
%   time_probe   时间坐标，s
%   EMF_probe    探测线圈反电动势，V
%
% 函数内部固定的探测线圈参数：
%   匝数：1匝
%   跨距：一对极，即2*pi/p机械角
%   起始空间位置：0 rad
%
% CSV包含三列：Time_s、RotorAngle_deg、ProbeEMF_V。

%% 1. 探测线圈参数
N_probe = 1;                    % 探测线圈匝数
probe_theta_start = 0;          % 线圈起始空间机械角，rad
probe_theta_span = 2*pi/p;      % 跨一对极
probe_polarity = 1;             % 若波形正负与实验相反，改成-1
probe_point_number = 1001;      % 空间积分点数

%% 2. 输入整理与检查
theta_airgap = theta_airgap(:).';
rotor_angle = rotor_angle(:);

% 要求首末点对应同一个机械位置，通常为0°和360°。
mechanical_span = rotor_angle(end)-rotor_angle(1);
if abs(mechanical_span-2*pi) > 1e-6
    error(['rotor_angle必须覆盖完整0~2*pi机械周期，' ...
        '当前范围为%.9f rad。'],mechanical_span);
end

%% 3. 对探测线圈覆盖区域积分，得到磁链
probe_theta_end = probe_theta_start+probe_theta_span;
probe_theta = linspace(probe_theta_start, ...
    probe_theta_end, ...
    probe_point_number);

probe_flux = zeros(numel(rotor_angle),1);

for index = 1:numel(rotor_angle)
    B_probe = interp1(theta_airgap, ...
        Bzr_matrix(index,:), ...
        probe_theta, ...
        'linear');
    
    if any(isnan(B_probe))
        error(['探测线圈积分范围超出了theta_airgap范围，' ...
            '请检查probe_theta_start和theta_airgap。']);
    end
    
    % 单匝磁通：Phi = lef*Rs*integral(Br dtheta)
    probe_flux(index) = probe_polarity*lef*Rs* ...
        trapz(probe_theta,B_probe);
end

% 探测线圈磁链
probe_lambda = N_probe*probe_flux;

%% 4. 周期中心差分求反电动势
% 最后一个360°点与第一个0°点重复，求导时先去掉重复端点。
N_period = numel(rotor_angle)-1;
rotor_angle_period = rotor_angle(1:N_period);
probe_lambda_period = probe_lambda(1:N_period);

dtheta_m = 2*pi/N_period;
omega_m = 2*pi*speed_rpm/60;

dlambda_dtheta_m = (circshift(probe_lambda_period,-1) - ...
    circshift(probe_lambda_period, 1)) / ...
    (2*dtheta_m);

% 法拉第电磁感应定律：e=-d(lambda)/dt
EMF_period = -omega_m*dlambda_dtheta_m;

% 补回360°重复端点，方便画完整周期波形。
EMF_probe = [EMF_period;EMF_period(1)];
time_probe = (rotor_angle-rotor_angle(1))/omega_m;

%% 5. 保存反电动势CSV
output_folder = 'probe_output';
if ~exist(output_folder,'dir')
    mkdir(output_folder);
end

angle_tag = makeAngleTag(alphad);
csv_file = fullfile(output_folder, ...
    ['probe_emf_alphad_',angle_tag,'.csv']);

RotorAngle_deg = (rotor_angle-rotor_angle(1))*180/pi;
Time_s = time_probe;
ProbeEMF_V = EMF_probe;

result_table = table(Time_s,RotorAngle_deg,ProbeEMF_V);
writetable(result_table,csv_file);

fprintf('探测线圈反电动势已保存至：%s\n',csv_file);

end

function tag = makeAngleTag(alpha_d)
% 文件名角度标签：
% 2.25 -> 225，13.5 -> 1350，21.375 -> 21375，0 -> 0。

if abs(alpha_d) < 1e-12
    tag = '0';
elseif abs(alpha_d*100-round(alpha_d*100)) < 1e-9
    tag = sprintf('%d',round(alpha_d*100));
else
    tag = sprintf('%d',round(alpha_d*1000));
end

end
