%% analyze_probe_emf_fft_simple.m
% 读取探测线圈反电动势CSV，进行FFT，并在命令行打印各次谐波幅值。
% 不生成新的CSV文件。

clc;
clear;
close all;

%% 1. 用户设置

% 反电动势CSV文件
csvFile = fullfile( ...
    'probe_output', ...
    'probe_emf_alphad_21375.csv');

% 电气基频，Hz
fe = 40;
 
% 极对数
p = 4;

% 需要显示到多少Hz
maxFrequency = 120;

%% 2. 读取CSV

if ~isfile(csvFile)
    error('找不到文件：%s',csvFile);
end

data = readtable(csvFile);

time = data.Time_s(:);
emf  = data.ProbeEMF_V(:);

%% 3. 删除0°和360°的重复端点

% 原CSV最后一个点360°与第一个点0°相同，FFT前删除最后一个点
if ismember('RotorAngle_deg',data.Properties.VariableNames)
    rotorAngle = data.RotorAngle_deg(:);

    if abs((rotorAngle(end)-rotorAngle(1))-360) < 1e-6
        time = time(1:end-1);
        emf  = emf(1:end-1);
    end
else
    % 没有机械角列时，用首末电压是否相同进行简单判断
    if abs(emf(end)-emf(1)) < 1e-8*max(1,max(abs(emf)))
        time = time(1:end-1);
        emf  = emf(1:end-1);
    end
end

%% 4. 去除直流分量

emf = emf-mean(emf);

%% 5. FFT

N  = length(emf);
dt = time(2)-time(1);
fs = 1/dt;
df = fs/N;

Y = fft(emf);

% 双边幅值
P2 = abs(Y)/N;

% 单边幅值
P1 = P2(1:floor(N/2)+1);

if rem(N,2) == 0
    % N为偶数，最后一个点为奈奎斯特点，不乘2
    P1(2:end-1) = 2*P1(2:end-1);
else
    % N为奇数，没有单独的奈奎斯特点
    P1(2:end) = 2*P1(2:end);
end

frequency = (0:length(P1)-1)'*df;

%% 6. 提取各次谐波幅值

% 机械基频
fm = fe/p;

% 最高机械谐波次数
maxHarmonic = floor(maxFrequency/fm);

harmonicOrder = (1:maxHarmonic)';
targetFrequency = harmonicOrder*fm;
electricalOrder = targetFrequency/fe;
amplitude = zeros(maxHarmonic,1);

for k = 1:maxHarmonic

    % 找到最接近目标频率的FFT频点
    [~,index] = min(abs(frequency-targetFrequency(k)));

    amplitude(k) = P1(index);
end

%% 7. 在命令行打印结果

result = table( ...
    harmonicOrder, ...
    targetFrequency, ...
    electricalOrder, ...
    amplitude, ...
    'VariableNames',{ ...
    'MechanicalHarmonic', ...
    'Frequency_Hz', ...
    'ElectricalOrder', ...
    'Amplitude_V'});

fprintf('\n================ FFT基本信息 ================\n');
fprintf('数据点数 N       = %d\n',N);
fprintf('采样间隔 dt      = %.10f s\n',dt);
fprintf('采样频率 fs      = %.4f Hz\n',fs);
fprintf('频率分辨率 df    = %.4f Hz\n',df);
fprintf('机械基频 fm      = %.4f Hz\n',fm);

fprintf('\n================ 各次谐波幅值 ================\n');
disp(result);

%% 8. 单独打印常用特征谐波

[~,idx14] = min(abs(frequency-fe/4));
[~,idx34] = min(abs(frequency-3*fe/4));
[~,idx1 ] = min(abs(frequency-fe));

fprintf('1/4次谐波：%.2f Hz，幅值 = %.8f V\n', ...
    fe/4,P1(idx14));

fprintf('3/4次谐波：%.2f Hz，幅值 = %.8f V\n', ...
    3*fe/4,P1(idx34));

fprintf('1次基波：  %.2f Hz，幅值 = %.8f V\n', ...
    fe,P1(idx1));

%% 9. 1/4次与3/4次谐波比值
if P1(idx34) > eps
    T_14_34 = P1(idx14)/P1(idx34);
else
    T_14_34 = Inf;
end
fprintf('1/4次与3/4次谐波幅值比 T = %.8f\n',T_14_34);
