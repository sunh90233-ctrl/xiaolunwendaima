clc;
clear;
close all;

%% ============================================================
% 400 r/min 两组数据精简处理程序
%
% 只输出：
% 1. 截取时间范围
% 2. 1/4次谐波幅值
% 3. 3/4次谐波幅值
% 4. 特征值T
% 5. 反演失磁角
% ============================================================

%% 1. 参数
nr = 400;                       % 转速，r/min
fm = nr/60;                     % 机械频率，Hz
Tm_ms = 1000/fm;                % 一个机械周期，ms = 150 ms

f14 = fm;                       % 1/4次谐波，Hz
f34 = 3*fm;                     % 3/4次谐波，Hz

p = 4;
alpha_pm = 0.95;
delta_deg = (1-alpha_pm)*180/(2*p);    % 1.125°

signalColumn = 2;

%% 2. 文件设置
fileName = [ ...
    "scope_0 - 副本.csv"; ...
    "scope_0.csv"];

% 第1个文件时间单位为ms，第2个文件时间单位为s
timeUnit = [ ...
    "ms"; ...
    "s"];

startTime_ms = 300;
endTime_ms = startTime_ms+Tm_ms;

%% 3. 文件目录
scriptFolder = fileparts(mfilename('fullpath'));

if isempty(scriptFolder)
    scriptFolder = pwd;
end

%% 4. 建立反演关系
% 将角度范围稍微扩展到25°，用于处理实验T略低于理论下限的情况
alpha0_grid_deg = linspace(0,25,300001);
alpha_eq_grid_deg = alpha0_grid_deg+delta_deg;

T_grid = calculate_T(alpha_eq_grid_deg,p);

% T随角度减小，插值前将其调整为递增
T_inverse = fliplr(T_grid);
alpha_inverse = fliplr(alpha0_grid_deg);

[T_unique,uniqueIndex] = unique(T_inverse,'stable');
alpha_unique = alpha_inverse(uniqueIndex);

%% 5. 逐文件处理
for fileIndex = 1:numel(fileName)

    csvPath = fullfile(scriptFolder,fileName(fileIndex));

    if ~isfile(csvPath)
        error('找不到文件：%s',csvPath);
    end

    %% 读取数据
    rawData = readmatrix(csvPath);

    timeRaw = rawData(:,1);
    signalRaw = rawData(:,signalColumn);

    validRow = isfinite(timeRaw) & isfinite(signalRaw);
    timeRaw = timeRaw(validRow);
    signalRaw = signalRaw(validRow);

    [timeRaw,sortIndex] = sort(timeRaw);
    signalRaw = signalRaw(sortIndex);

    [timeRaw,uniqueIndexTime] = unique(timeRaw,'stable');
    signalRaw = signalRaw(uniqueIndexTime);

    %% 时间单位统一为ms
    switch lower(timeUnit(fileIndex))
        case "ms"
            time_ms = timeRaw;

        case "s"
            time_ms = timeRaw*1000;

        otherwise
            error('时间单位设置错误。');
    end

    %% 截取300~450 ms
    selectedIndex = ...
        time_ms >= startTime_ms & ...
        time_ms < endTime_ms;

    t_ms = time_ms(selectedIndex);
    y = signalRaw(selectedIndex);

    if numel(t_ms) < 10
        error('文件%s在300~450 ms内没有足够数据。',fileName(fileIndex));
    end

    t_s = (t_ms-t_ms(1))/1000;

    %% 最小二乘法提取幅值
    A14 = extract_amplitude(t_s,y,f14);
    A34 = extract_amplitude(t_s,y,f34);

    T_value = A14/A34;

    %% 反演失磁角
    alpha_est_deg = interp1( ...
        T_unique, ...
        alpha_unique, ...
        T_value, ...
        'pchip', ...
        'extrap');

    %% 精简输出
    fprintf('\n');
    fprintf('文件：%s\n',fileName(fileIndex));
    fprintf('截取时间：%.0f ms ~ %.0f ms\n', ...
        startTime_ms,endTime_ms);
    fprintf('1/4次谐波幅值：%.9f\n',A14);
    fprintf('3/4次谐波幅值：%.9f\n',A34);
    fprintf('T值：%.9f\n',T_value);
    fprintf('反演失磁角：%.6f deg\n',alpha_est_deg);
end

%% ============================================================
% 局部函数1：最小二乘法提取单个频率幅值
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
