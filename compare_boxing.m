clc,clear,close all;


alphad = 18.00;

if abs(alphad - 21.375) < 1e-5
    string1 = sprintf('%d',2250);
else
    string1 = sprintf('%d',round(alphad*100));
end

if abs(alphad*100-round(alphad*100)) < 1e-9
    string2 = sprintf('%d',round(alphad*100));
else
    string2 = sprintf('%d',round(alphad*1000));
end

fem = ['FEA_EMF_ad=',string1];
sdm = ['probe_emf_alphad_',string2];

csvfile1 = fullfile(...
    'FEM',...
    [fem,'.csv']);

csvfile2 = fullfile(...
    'probe_output',...
    [sdm,'.csv']);

fem_data = readmatrix(csvfile1);
time_fem = fem_data(:,1);
volate_fem = -fem_data(:,2);

sdm_data = readmatrix(csvfile2);
time_sdm = sdm_data(:,1);


volate_sdm = -sdm_data(:,3);


femVoltageScale = detect_fem_voltage_scale(csvfile1);
volate_fem = volate_fem*femVoltageScale;


time_sdm = time_sdm*1000;

%% 2. 清除无效数据，并将两组时间都从 0 ms 开始
valid_fem = isfinite(time_fem) & isfinite(volate_fem);
time_fem = time_fem(valid_fem);
volate_fem = volate_fem(valid_fem);

valid_sdm = isfinite(time_sdm) & isfinite(volate_sdm);
time_sdm = time_sdm(valid_sdm);
volate_sdm = volate_sdm(valid_sdm);

time_fem = time_fem-time_fem(1);
time_sdm = time_sdm-time_sdm(1);

% 排序并去除重复时间点
[time_fem,sortIndex] = sort(time_fem);
volate_fem = volate_fem(sortIndex);
[time_fem,uniqueIndex] = unique(time_fem,'stable');
volate_fem = volate_fem(uniqueIndex);

[time_sdm,sortIndex] = sort(time_sdm);
volate_sdm = volate_sdm(sortIndex);
[time_sdm,uniqueIndex] = unique(time_sdm,'stable');
volate_sdm = volate_sdm(uniqueIndex);

%% 3. 确定一个机械周期
% 当前两组数据均为 600 r/min，对应一个机械周期 100 ms。
% 这里同时利用数据长度进行检查，防止文件末端稍有误差。
Tm_ms = min(time_fem(end),time_sdm(end));

if Tm_ms <= 0
    error('无法从 CSV 数据中获得有效的机械周期。');
end

% 只保留一个周期，末端的重复周期点不参与周期插值。
toleranceTime = max(1e-10,1e-9*Tm_ms);
keep_fem = time_fem >= 0 & time_fem < Tm_ms-toleranceTime;
keep_sdm = time_sdm >= 0 & time_sdm < Tm_ms-toleranceTime;

time_fem = time_fem(keep_fem);
volate_fem = volate_fem(keep_fem);
time_sdm = time_sdm(keep_sdm);
volate_sdm = volate_sdm(keep_sdm);

%% 4. 插值到相同的等间隔时间网格
% 对齐时仅使用插值后的数据；不会对两种方法的实际幅值进行缩放。
Nalign = 4096;
time_common = (0:Nalign-1).'*Tm_ms/Nalign;

fem_uniform = periodic_interp(...
    time_fem,volate_fem,time_common,Tm_ms);

sdm_uniform = periodic_interp(...
    time_sdm,volate_sdm,time_common,Tm_ms);

%% 5. 自动判断子域法波形的极性和循环时间平移
% 仅在相位识别过程中进行零均值和标准差归一化，
% 最终绘图仍保留 FEM 与 SDM 各自真实的电压幅值。
fem_for_align = fem_uniform-mean(fem_uniform);
sdm_for_align = sdm_uniform-mean(sdm_uniform);

femStd = std(fem_for_align);
sdmStd = std(sdm_for_align);

if femStd < eps || sdmStd < eps
    error('波形幅值过小，无法进行相位对齐。');
end

fem_for_align = fem_for_align/femStd;
sdm_for_align = sdm_for_align/sdmStd;

% 候选 1：保持 SDM 极性
corrPositive = real(ifft(...
    fft(fem_for_align).*conj(fft(sdm_for_align))));
[maxCorrPositive,indexPositive] = max(corrPositive);

% 候选 2：将 SDM 反相
corrNegative = real(ifft(...
    fft(fem_for_align).*conj(fft(-sdm_for_align))));
[maxCorrNegative,indexNegative] = max(corrNegative);

if maxCorrNegative > maxCorrPositive
    sdmSignFactor = -1;
    shiftIndex = indexNegative;
else
    sdmSignFactor = 1;
    shiftIndex = indexPositive;
end

% MATLAB 数组下标从 1 开始，因此循环平移样本数需减 1。
shiftSamples = shiftIndex-1;

% 将大于半个周期的正向平移写成等效的负向平移。
if shiftSamples > Nalign/2
    shiftSamples = shiftSamples-Nalign;
end

sdm_aligned = circshift(...
    sdmSignFactor*sdm_uniform,shiftSamples);

shiftTime_ms = shiftSamples*Tm_ms/Nalign;

% 计算对齐后相关系数，仅用于检查对齐效果。
correlationMatrix = corrcoef(fem_uniform,sdm_aligned);
alignedCorrelation = correlationMatrix(1,2);

%% 6. 绘图：尺寸与原先的小图代码一致，不执行 SVG 导出
figureWidth_cm  = 4.40;
figureHeight_cm = 3.55;

fontSizeTick   = 6.4;
fontSizeLabel  = 7.2;
fontSizeLegend = 5.4;

blueColor   = [0.0000,0.4470,0.7410];
orangeColor = [0.8500,0.3250,0.0980];

fixedYLimit = 1;

figSingle = figure(...
    'Color','w',...
    'Renderer','painters',...
    'Units','centimeters',...
    'Position',[2,2,figureWidth_cm,figureHeight_cm],...
    'PaperUnits','centimeters',...
    'PaperPositionMode','manual',...
    'PaperPosition',[0,0,figureWidth_cm,figureHeight_cm],...
    'PaperSize',[figureWidth_cm,figureHeight_cm],...
    'InvertHardcopy','off');

ax = axes(figSingle,...
    'Units','normalized',...
    'Position',[0.225,0.225,0.695,0.745]);

hold(ax,'on');
box(ax,'on');
grid(ax,'on');

% 子域法：蓝色实线
plot(ax,...
    time_common,...
    sdm_aligned,...
    'Color',blueColor,...
    'LineStyle','-',...
    'LineWidth',1.05,...
    'DisplayName','Subdomain');

% 有限元：橙色虚线
plot(ax,...
    time_common,...
    fem_uniform,...
    'Color',orangeColor,...
    'LineStyle','--',...
    'LineWidth',1.05,...
    'DisplayName','FEM');

xlim(ax,[0,Tm_ms]);
xticks(ax,[0,25,50,75,100]);

ylim(ax,[-fixedYLimit,fixedYLimit]);
yticks(ax,[-1,-0.5,0,0.5,1]);

xlabel(ax,'Time (ms)',...
    'FontName','Times New Roman',...
    'FontSize',fontSizeLabel,...
    'Interpreter','none');

ylabel(ax,'Back EMF (V)',...
    'FontName','Times New Roman',...
    'FontSize',fontSizeLabel,...
    'Interpreter','none');

set(ax,...
    'FontName','Times New Roman',...
    'FontSize',fontSizeTick,...
    'FontAngle','normal',...
    'TickLabelInterpreter','none',...
    'LineWidth',0.55,...
    'TickDir','in',...
    'TickLength',[0.020,0.020],...
    'Layer','top',...
    'GridAlpha',0.20,...
    'MinorGridAlpha',0.08);

legendHandle = legend(ax,...
    'Location','south',...
    'FontName','Times New Roman',...
    'FontSize',fontSizeLegend,...
    'Interpreter','none',...
    'Box','on');

try
    legendHandle.ItemTokenSize = [13,6];
catch
    % 较旧 MATLAB 版本可能不支持 ItemTokenSize。
end
%% 7. 导出 SVG 图片

% compare.m 所在的文件夹
scriptFolder = fileparts(mfilename('fullpath'));

if isempty(scriptFolder)
    scriptFolder = pwd;
end

% SVG 图片保存文件夹
exportFolder = fullfile(...
    scriptFolder,...
    'figure_compare_femandsdm');

% 文件夹不存在时自动创建
if ~exist(exportFolder,'dir')
    mkdir(exportFolder);
end

% 设置导出的 SVG 文件名
outputSvg = fullfile(...
    exportFolder,...
    ['compare_femandsdm_alphad_',string2,'.svg']);

% 导出为矢量 SVG
print(...
    figSingle,...
    outputSvg,...
    '-dsvg',...
    '-painters');

fprintf('Exported SVG file           = %s\n',outputSvg);
%% 8. 在命令行显示本次自动对齐结果
fprintf('\n====================================================\n');
fprintf('Demagnetization angle       = %.3f deg\n',alphad);
fprintf('SDM polarity factor         = %+d\n',sdmSignFactor);
fprintf('SDM circular time shift     = %.6f ms\n',shiftTime_ms);
fprintf('Correlation after alignment = %.8f\n',alignedCorrelation);
fprintf('FEM peak magnitude          = %.6f V\n',max(abs(fem_uniform)));
fprintf('SDM peak magnitude          = %.6f V\n',max(abs(sdm_aligned)));
fprintf('The figure is displayed only and is not exported.\n');

%% =========================================================
% Local function 1: detect the FEM voltage unit from CSV header
%% =========================================================
function voltageScale = detect_fem_voltage_scale(csvFile)

fileID = fopen(csvFile,'r');

if fileID < 0
    error('无法打开有限元 CSV 文件：%s',csvFile);
end

headerLine = fgetl(fileID);
fclose(fileID);

if contains(headerLine,'[mV]','IgnoreCase',true)
    voltageScale = 1e-3;
elseif contains(headerLine,'[uV]','IgnoreCase',true) || ...
        contains(headerLine,'[?V]','IgnoreCase',true)
    voltageScale = 1e-6;
elseif contains(headerLine,'[V]','IgnoreCase',true)
    voltageScale = 1;
else
    warning('未识别 FEM 电压单位，默认按 V 处理：%s',csvFile);
    voltageScale = 1;
end
end

%% =========================================================
% Local function 2: periodic linear interpolation
%% =========================================================
function uUniform = periodic_interp(t,u,tUniform,Tperiod)

t = t(:);
u = u(:);
tUniform = tUniform(:);

if numel(t) < 2
    error('周期插值至少需要两个有效采样点。');
end

% 在周期左右各补一个点，保证 0 ms 附近能够周期插值。
tExtended = [t(end)-Tperiod;t;t(1)+Tperiod];
uExtended = [u(end);u;u(1)];

uUniform = interp1(...
    tExtended,...
    uExtended,...
    tUniform,...
    'linear');
end
