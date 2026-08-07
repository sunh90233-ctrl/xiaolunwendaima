clc;
clear;
close all;

%% ============================================================
% 300 r/min 两组数据最终精简版
%
% 文件：
%   1) scope_0 - 副本(4).csv
%   2) scope_0(3).csv
%
% 处理方法：
%   - 不使用CSV中精度不足的时间列；
%   - 按采样频率fs=50000 Hz重建时间；
%   - 使用完整1 s、共50000个采样点；
%   - 用固定频率最小二乘法提取5 Hz和15 Hz幅值；
%   - 输出T值和反演失磁角。
% ============================================================

%% 1. 参数
nr = 300;                         % 转速，r/min
fm = nr/60;                       % 机械频率，Hz = 5 Hz

f14 = fm;                         % 1/4次谐波，5 Hz
f34 = 3*fm;                       % 3/4次谐波，15 Hz

fs = 50000;                       % 采样频率，Hz
analysisDuration_s = 1.0;         % 使用完整1 s

p = 4;                            % 极对数
alpha_pm = 0.95;                  % 极弧系数
delta_deg = (1-alpha_pm)*180/(2*p);   % 1.125°

signalColumn = 2;                 % 第2列为待分析信号

%% 2. 文件
fileName = [ ...
    "scope_0 - 副本.csv"; ...
    "scope_0.csv"];

%% 3. 文件目录
scriptFolder = fileparts(mfilename('fullpath'));

if isempty(scriptFolder)
    scriptFolder = pwd;
end

%% 4. 建立T-alpha_d0反演关系
% 稍微扩展角度范围，允许实验边界附近的小幅外推
alpha0_grid_deg = linspace(0,25,300001);
alpha_eq_grid_deg = alpha0_grid_deg+delta_deg;

T_grid = calculate_T(alpha_eq_grid_deg,p);

% 按T递增排序，便于interp1
[T_sorted,sortIndex] = sort(T_grid);
alpha_sorted = alpha0_grid_deg(sortIndex);

% 删除重复T值
[T_unique,uniqueIndex] = unique(T_sorted,'stable');
alpha_unique = alpha_sorted(uniqueIndex);

%% 5. 逐文件处理
for fileIndex = 1:numel(fileName)

    csvPath = fullfile(scriptFolder,fileName(fileIndex));

    if ~isfile(csvPath)
        error('找不到文件：%s',csvPath);
    end

    %% 5.1 读取数据
    rawData = readmatrix(csvPath);

    if size(rawData,2) < signalColumn
        error('文件%s列数不足。',fileName(fileIndex));
    end

    signalRaw = rawData(:,signalColumn);

    % 仅删除信号列中的非数值行
    signalRaw = signalRaw(isfinite(signalRaw));

    if numel(signalRaw) < fs*analysisDuration_s
        error('文件%s有效采样点不足1 s。',fileName(fileIndex));
    end

    %% 5.2 使用前50000个采样点
    N = round(fs*analysisDuration_s);

    y = signalRaw(1:N);

    % 按采样点序号重建时间
    t_s = (0:N-1)'/fs;

    %% 5.3 最小二乘法提取谐波幅值
    A14 = extract_amplitude(t_s,y,f14);
    A34 = extract_amplitude(t_s,y,f34);

    T_value = A14/A34;

    %% 5.4 反演失磁角
    alpha_est_deg = interp1( ...
        T_unique, ...
        alpha_unique, ...
        T_value, ...
        'pchip', ...
        'extrap');

    %% 5.5 精简输出
    fprintf('\n');
    fprintf('文件：%s\n',fileName(fileIndex));
    fprintf('截取时间：0 ms ~ 1000 ms（完整1 s）\n');
    fprintf('采样点数：%d\n',N);
    fprintf('1/4次谐波幅值：%.9f\n',A14);
    fprintf('3/4次谐波幅值：%.9f\n',A34);
    fprintf('T值：%.9f\n',T_value);
    fprintf('反演失磁角：%.6f deg\n',alpha_est_deg);
end

%% ============================================================
% 局部函数1：固定频率最小二乘法提取幅值
% ============================================================
function amplitude = extract_amplitude(t_s,y,f)

    t_s = t_s(:);
    y = y(:);

    X = [ ...
        ones(size(t_s)), ...
        cos(2*pi*f*t_s), ...
        sin(2*pi*f*t_s)];

    coefficient = X\y;

    amplitude = hypot( ...
        coefficient(2), ...
        coefficient(3));
end

%% ============================================================
% 局部函数2：计算T(alpha_d)
% ============================================================
function T = calculate_T(alpha_d_deg,p)

    alpha_d = deg2rad(alpha_d_deg);

    n1 = 1;
    n3 = 3;

    S41 = p.*( ...
        cos(p.*alpha_d).* ...
        cos(n1.*alpha_d-n1*pi/(2*p)) ...
        -cos(n1*pi/(2*p)) ) ...
        +n1.*sin(p.*alpha_d).* ...
        sin(n1.*alpha_d-n1*pi/(2*p));

    S43 = p.*( ...
        cos(p.*alpha_d).* ...
        cos(n3.*alpha_d-n3*pi/(2*p)) ...
        -cos(n3*pi/(2*p)) ) ...
        +n3.*sin(p.*alpha_d).* ...
        sin(n3.*alpha_d-n3*pi/(2*p));

    T = 7.*S41./(15.*S43);
end
