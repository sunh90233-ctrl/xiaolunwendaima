clc;
clear;
close all;

%% ============================================================
% 全转速自适应（50, 200, 400, 600 rpm）
% SDM (Subdomain Method) vs Experiment 谐波相位对比
% 说明：彻底隐藏 SDM 与 Experiment 中的 1 次（1阶）和 2 次（2阶）整数次谐波相位
% ============================================================

%% 1. 选择实验 CSV 文件

[fileName, filePath] = uigetfile( ...
    '*.csv', '选择实验反电势 CSV 文件');

if isequal(fileName, 0)
    error('未选择任何实验 CSV 文件。');
end

csvPath = fullfile(filePath, fileName);
dataExp = readmatrix(csvPath);

%% 2. 智能解析转速 (nr) 与 电压列 (voltageColumn)

% (1) 根据文件名自动提取转速 nr
if contains(fileName, '600')
    nr = 600;
elseif contains(fileName, '400')
    nr = 400;
elseif contains(fileName, '200')
    nr = 200;
elseif contains(fileName, '50')
    nr = 50;
else
    nr = 600; % 默认 600
end

% (2) 根据转速与工况自动识别最精确的电压数据列
if contains(fileName, '200rpm-noload') || contains(fileName, '50rpm')
    voltageColumn = 3; % 第 3 列
else
    voltageColumn = 2; % 第 2 列
end

j = 1;                      % 失磁磁极编号
experimentSignFactor = -1;  % 实验电压方向修正系数
hideAtOrders1And2 = true;   % 隐藏 1 阶和 2 阶整数次谐波

%% 3. 读取 SDM 数据（固定来自 j7.csv，固有周期 0.1s）

sdmFileName = sprintf('j%d.csv', j);
sdmCsvPath = fullfile('sdm_different_j', sdmFileName);

if ~exist(sdmCsvPath, 'file')
    error('SDM 文件不存在: %s', sdmCsvPath);
end

dataSDM = readmatrix(sdmCsvPath);
tSDM_s = pd_to_num(dataSDM(:, 1));
uSDM_raw = pd_to_num(dataSDM(:, 3));

validSDM = isfinite(tSDM_s) & isfinite(uSDM_raw);
tSDM_s = tSDM_s(validSDM);
uSDM_raw = uSDM_raw(validSDM);

%% 4. 电机参数与频率计算

p = 4;                      % 极对数
nList = (1:8).';
harmonicOrders = nList / p;
harmonicLabels = {'1/4','1/2','3/4','1','5/4','3/2','7/4','2'};

% 实验频率参数
fm_exp = nr / 60;
Tm_exp = 1 / fm_exp;
harmonicFreqHz_exp = nList * fm_exp;

% SDM 固有频率参数 (600 rpm -> 10 Hz)
fm_sdm = 10.0;
Tm_sdm = 1 / fm_sdm;
harmonicFreqHz_sdm = nList * fm_sdm;

%% 5. 实验数据截取与拟合

tExp_ms = dataExp(:, 1);
uExp_raw = dataExp(:, voltageColumn);

validExp = isfinite(tExp_ms) & isfinite(uExp_raw);
tExp_ms = tExp_ms(validExp);
uExp_raw = uExp_raw(validExp);

tAllExp = tExp_ms / 1000;
uAllExp = experimentSignFactor * uExp_raw;
tAllExp = tAllExp - tAllExp(1);
dtExp = median(diff(tAllExp));

% 截取当前转速下的一个完整机械周期 Tm
toleranceExp = 0.25 * dtExp;
periodIndexExp = tAllExp >= -toleranceExp & tAllExp <= Tm_exp + toleranceExp;
tExp = tAllExp(periodIndexExp);
uExp = uAllExp(periodIndexExp);

if abs(tExp(end) - Tm_exp) <= 2 * dtExp
    tExp = tExp(1:end-1);
    uExp = uExp(1:end-1);
end
uExp = uExp - mean(uExp);

% SDM 截取固有周期 (0.1s) 并取反方向
tAllSDM = tSDM_s - tSDM_s(1);
uAllSDM = -1 * uSDM_raw;
dtSDM = median(diff(tAllSDM));

periodIndexSDM = tAllSDM >= -0.25*dtSDM & tAllSDM <= Tm_sdm + 0.25*dtSDM;
tSDM = tAllSDM(periodIndexSDM);
uSDM = uAllSDM(periodIndexSDM);

if abs(tSDM(end) - Tm_sdm) <= 2 * dtSDM
    tSDM = tSDM(1:end-1);
    uSDM = uSDM(1:end-1);
end
uSDM = uSDM - mean(uSDM);

%% 6. 相位计算与符号修正

[~, phaseExpRaw] = fit_harmonic_phase(tExp, uExp, harmonicFreqHz_exp);
[~, phaseSDMRaw] = fit_harmonic_phase(tSDM, uSDM, harmonicFreqHz_sdm);

% 理论磁极修正
coefficientPhase = zeros(size(nList));
for k = 1:numel(nList)
    n = nList(k);
    if n == p
        signedCoefficient = 0;
    else
        signedCoefficient = (-1)^(j-1) * 4 / (pi*(p^2 - n^2)) * ...
            cos(n*pi/(2*p)) * sin(n*pi/p);
    end
    if signedCoefficient < -1e-12
        coefficientPhase(k) = pi;
    else
        coefficientPhase(k) = 0;
    end
end

phaseExp = wrap_to_pi_local(phaseExpRaw - coefficientPhase);
phaseSDM = wrap_to_pi_local(phaseSDMRaw - coefficientPhase);

% 同步隐藏实验 (Experiment) 和 SDM 在中间两个整数次 (1 阶与 2 阶) 谐波处的相位
phaseExpForPlot = phaseExp;
phaseSDMForPlot = phaseSDM;

if hideAtOrders1And2
    % 找到横坐标为 1 和 2 的阶次索引（即 1 次和 2 次谐波）
    removeIndex = abs(harmonicOrders - 1) < 1e-12 | abs(harmonicOrders - 2) < 1e-12;
    
    phaseExpForPlot(removeIndex) = NaN;
    phaseSDMForPlot(removeIndex) = NaN; % 强制将 SDM 的 1 和 2 阶点设为 NaN
end

%% 7. IEEE 尺寸图像绘制 (42 mm × 35 mm)

figWidth_cm  = 4.20;
figHeight_cm = 3.50;

fig = figure( ...
    'Color','w', ...
    'Renderer','painters', ...
    'Units','centimeters', ...
    'Position',[3,3,figWidth_cm,figHeight_cm], ...
    'PaperUnits','centimeters', ...
    'PaperPositionMode','manual', ...
    'PaperPosition',[0,0,figWidth_cm,figHeight_cm], ...
    'PaperSize',[figWidth_cm,figHeight_cm], ...
    'InvertHardcopy','off');

ax = axes(fig, ...
    'Units','normalized', ...
    'Position',[0.195,0.275,0.755,0.650]);

% SDM 蓝色实线带圆圈（使用 phaseSDMForPlot，1 阶和 2 阶自动隐藏）
hSDM = plot(ax, ...
    harmonicOrders, phaseSDMForPlot, ...
    '-o', ...
    'Color', [0, 0.4470, 0.7410], ...
    'LineWidth', 0.90, ...
    'MarkerSize', 3.2, ...
    'MarkerFaceColor', 'w', ...
    'DisplayName', 'SDM');

hold(ax, 'on');

% Experiment 橙/灰色虚线带三角形（使用 phaseExpForPlot，1 阶和 2 阶自动隐藏）
hExp = plot(ax, ...
    harmonicOrders, phaseExpForPlot, ...
    '--^', ...
    'Color', [0.8500, 0.3250, 0.0980], ...
    'LineWidth', 0.90, ...
    'MarkerSize', 3.2, ...
    'MarkerFaceColor', [0.70, 0.70, 0.70], ...
    'MarkerEdgeColor', [0.25, 0.25, 0.25], ...
    'DisplayName', 'Experiment');

grid(ax, 'on'); box(ax, 'on');
xlim(ax, [1/4, 2]); ylim(ax, [-pi, pi]);

xticks(ax, harmonicOrders); xticklabels(ax, harmonicLabels);
yticks(ax, [-pi, -pi/2, 0, pi/2, pi]); yticklabels(ax, {'-\pi','-\pi/2','0','\pi/2','\pi'});

set(ax, ...
    'FontName', 'Times New Roman', ...
    'FontSize', 5.2, ...
    'LineWidth', 0.55, ...
    'TickDir', 'in', ...
    'Layer', 'top');

xlabel(ax, 'Harmonic order', 'FontName', 'Times New Roman', 'FontSize', 6.2);
ylabel(ax, 'Phase (rad)', 'FontName', 'Times New Roman', 'FontSize', 6.2);

leg = legend(ax, [hSDM, hExp], {'SDM', 'Experiment'}, ...
    'Location', 'south', 'Orientation', 'vertical', 'Box', 'on', ...
    'FontName', 'Times New Roman', 'FontSize', 4.6);
set(leg, 'Color', 'w', 'EdgeColor', [0.25, 0.25, 0.25], 'LineWidth', 0.45);

try, leg.ItemTokenSize = [6, 4]; catch, end

%% 8. 自动导出 SVG 至 figure_shiyanandsdm 文件夹

outputDir = 'figure_shiyanandsdm';
if ~exist(outputDir, 'dir'), mkdir(outputDir); end

[~, csvPureName, ~] = fileparts(fileName);
outputSvg = fullfile(outputDir, [csvPureName, '.svg']);

try
    exportgraphics(fig, outputSvg, 'ContentType', 'vector', 'BackgroundColor', 'white');
catch
    print(fig, outputSvg, '-dsvg', '-painters');
end

fprintf('\n成功处理 [%s] (自动识别转速: %d rpm, 数据列: %d)\n', fileName, nr, voltageColumn);
fprintf('SVG 矢量图片已保存至: %s\n', outputSvg);

%% ============================================================
% 辅助函数
% ============================================================

function [amplitude, phase] = fit_harmonic_phase(t, u, freqHz)
    t = t(:); u = u(:); freqHz = freqHz(:);
    X = zeros(numel(t), 2*numel(freqHz));
    for k = 1:numel(freqHz)
        omega = 2*pi*freqHz(k);
        X(:, 2*k-1) = sin(omega*t);
        X(:, 2*k)   = cos(omega*t);
    end
    coefficient = X\u;
    a = coefficient(1:2:end);
    b = coefficient(2:2:end);
    amplitude = sqrt(a.^2 + b.^2);
    phase = wrap_to_pi_local(atan2(b, a));
end

function phase = wrap_to_pi_local(phase)
    phase = mod(phase + pi, 2*pi) - pi;
end

function vec = pd_to_num(col)
    if iscell(col)
        vec = cellfun(@str2double, col);
    elseif isstring(col)
        vec = double(col);
    else
        vec = double(col);
    end
end

