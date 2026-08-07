clc; clear; close all;

%% =====================================================
% 1. 参数定义与数据读取（对齐原代码2逻辑）
% ======================================================
j = 2;                           % 极号, j=1,...,2p
p = 4;                           % 极对数
fm = 600 / 60;                   % 机械频率 10 Hz
f1 = p * fm;                      % 电气基频 40 Hz

harmonicOrders = (1:8) / 4;       % 比较的阶次：1/4, 1/2, ..., 2
harmonicLabels = {'1/4', '1/2', '3/4', '1', '5/4', '3/2', '7/4', '2'};
harmonicFreq_Hz = harmonicOrders * f1;

% 文件路径
fem_name = sprintf('j%d', j);
csvfile1 = fullfile('fem_different_j', [fem_name, '.csv']);
csvfile2 = fullfile('sdm_different_j', [fem_name, '.csv']);
csvfile3 = fullfile('mmf_different_j', [fem_name, '.csv']);

data_fem = readmatrix(csvfile1);
data_sdm = readmatrix(csvfile2);
data_mmf = readmatrix(csvfile3);

% 单位换算与统一：时间转换为 ms，电压转换为 V
time_fem  = data_fem(:, 1);
volate_fem = data_fem(:, 2) / 1000;

time_sdm  = data_sdm(:, 1) * 1000;
volate_sdm = data_sdm(:, 3);

time_mmf  = data_mmf(:, 1) * 1000;
volate_mmf = data_mmf(:, 2);

%% =====================================================
% 2. 波形极性检测与符号自动校正
% ======================================================
interp_fem = interp1(time_fem, volate_fem, time_mmf, 'linear', 'extrap');
if dot(interp_fem, volate_mmf) < 0
    volate_fem = -volate_fem;
end

interp_sdm = interp1(time_sdm, volate_sdm, time_mmf, 'linear', 'extrap');
if dot(interp_sdm, volate_mmf) < 0
    volate_sdm = -volate_sdm;
end

%% =====================================================
% 3. 精确计算相位 (完美还原代码2逻辑)
% ======================================================
% (1) MMF 按照解析论文理论公式直接计算相位（包含全部 8 个阶次连线）
harmonicPhaseTheory = wrap_to_pi_local(-harmonicOrders * (2*j + 1) * pi/2);

% (2) 提取 MMF, FEM, SDM 的波形原始 FFT 相位与幅值
[phaseSin_mmf, amp_mmf] = get_raw_fft_phase(time_mmf/1000, volate_mmf, harmonicFreq_Hz);
[phaseSin_fem, amp_fem] = get_raw_fft_phase(time_fem/1000, volate_fem, harmonicFreq_Hz);
[phaseSin_sdm, amp_sdm] = get_raw_fft_phase(time_sdm/1000, volate_sdm, harmonicFreq_Hz);

% (3) 参照代码2：利用解析波形幅值不为0的项，计算 FFT 表达与论文公式的相位修正量
validAnalyticalPhase = amp_mmf > max(amp_mmf) * 1e-3;
phaseConventionCorrection = zeros(size(harmonicOrders));
phaseConventionCorrection(validAnalyticalPhase) = wrap_to_pi_local( ...
    harmonicPhaseTheory(validAnalyticalPhase) - phaseSin_mmf(validAnalyticalPhase));

% (4) 将 FEM 与 SDM 相位通过修正量映射到解析表达式规范
harmonicPhaseFEM = wrap_to_pi_local(phaseSin_fem + phaseConventionCorrection);
harmonicPhaseSDM = wrap_to_pi_local(phaseSin_sdm + phaseConventionCorrection);

% (5) 过滤 FEM 与 SDM 的无效点：1 次谐波与 2 次谐波以及零幅值阶次设为 NaN
invalidMask = (amp_mmf <= max(amp_mmf)*1e-3) | ...
    (harmonicOrders == 1) | ...
    (harmonicOrders == 2);

harmonicPhaseFEM_plot = harmonicPhaseFEM;
harmonicPhaseFEM_plot(invalidMask) = NaN;

harmonicPhaseSDM_plot = harmonicPhaseSDM;
harmonicPhaseSDM_plot(invalidMask) = NaN;

%% =====================================================
% 4. IEEE 双栏组合图绘制 (88mm x 38mm)
% ======================================================
combinedWidth_cm  = 8.80;   % 组合图总宽度
combinedHeight_cm = 3.80;   % 组合图总高度

fontSizeTick  = 5.2;
fontSizeLabel = 6.2;
fontSizeLeg   = 4.2;

colorMMF = [0, 0.4470, 0.7410];       % 蓝色
colorSDM = [0.9290, 0.6940, 0.1250];   % 黄色/金色
colorFEM = [0.8500, 0.3250, 0.0980];   % 亮红色

figCombined = figure( ...
    'Color', 'w', ...
    'Renderer', 'painters', ...
    'Units', 'centimeters', ...
    'Position', [2, 2, combinedWidth_cm, combinedHeight_cm], ...
    'PaperUnits', 'centimeters', ...
    'PaperPositionMode', 'manual', ...
    'PaperPosition', [0, 0, combinedWidth_cm, combinedHeight_cm], ...
    'PaperSize', [combinedWidth_cm, combinedHeight_cm], ...
    'InvertHardcopy', 'off');

%% ---------------- (a) 反电势波形对比 ----------------
axC1 = axes(figCombined, ...
    'Units', 'normalized', ...
    'Position', [0.090, 0.235, 0.385, 0.655]);

hWaveM = plot(axC1, time_mmf, volate_mmf, '-', 'Color', colorMMF, 'LineWidth', 1.30, 'DisplayName', 'MMF-permeance');
hold(axC1, 'on');
hWaveS = plot(axC1, time_sdm, volate_sdm, ':', 'Color', colorSDM, 'LineWidth', 1.10, 'DisplayName', 'SDM');
hWaveF = plot(axC1, time_fem, volate_fem, '--', 'Color', colorFEM, 'LineWidth', 1.00, 'DisplayName', 'FEM');

yline(axC1, 0, ':', 'Color', [0.25, 0.25, 0.25], 'LineWidth', 0.45, 'HandleVisibility', 'off');

grid(axC1, 'on'); box(axC1, 'on');
xlabel(axC1, 'Time (ms)', 'FontName', 'Times New Roman', 'FontSize', fontSizeLabel);
ylabel(axC1, 'Back EMF (V)', 'FontName', 'Times New Roman', 'FontSize', fontSizeLabel);

xlim(axC1, [0, 100]);
ylim(axC1, [-1, 1]);

set(axC1, 'FontName', 'Times New Roman', 'FontSize', fontSizeTick, ...
    'LineWidth', 0.55, 'TickDir', 'in', 'Layer', 'top', ...
    'GridAlpha', 0.18, 'MinorGridAlpha', 0.10);

legC1 = legend(axC1, [hWaveM, hWaveF, hWaveS], {'MMF-permeance', 'FEM', 'SDM'}, ...
    'Location', 'northeast', 'Orientation', 'vertical', 'Box', 'on', ...
    'FontName', 'Times New Roman', 'FontSize', fontSizeLeg);
set(legC1, 'Color', 'w', 'EdgeColor', [0.35, 0.35, 0.35], 'LineWidth', 0.45);
legC1.ItemTokenSize = [6, 4];

%% ---------------- (b) 谐波相位对比 ----------------
axC2 = axes(figCombined, ...
    'Units', 'normalized', ...
    'Position', [0.585, 0.235, 0.380, 0.655]);

% MMF 采用实线加数据点（画出完整的蓝色理论折线）
hPhaseM = plot(axC2, harmonicOrders, harmonicPhaseTheory, '-o',  'Color', colorMMF, 'LineWidth', 0.90, 'MarkerSize', 3.8, 'MarkerFaceColor', 'w');
hold(axC2, 'on');

% FEM 与 SDM 设置 'LineStyle', 'none'，仅绘制散点标记（与你发送的图片表现完全相同）
hPhaseF = plot(axC2, harmonicOrders, harmonicPhaseFEM_plot, '^', 'Color', colorFEM, 'LineStyle', 'none', 'LineWidth', 0.90, 'MarkerSize', 3.5, 'MarkerFaceColor', 'w');
hPhaseS = plot(axC2, harmonicOrders, harmonicPhaseSDM_plot, 's', 'Color', colorSDM, 'LineStyle', 'none', 'LineWidth', 0.90, 'MarkerSize', 2.8, 'MarkerFaceColor', 'w');

grid(axC2, 'on'); box(axC2, 'on');
xlabel(axC2, 'Harmonic order', 'FontName', 'Times New Roman', 'FontSize', fontSizeLabel);
ylabel(axC2, 'Phase (rad)', 'FontName', 'Times New Roman', 'FontSize', fontSizeLabel);

xlim(axC2, [1/4, 2]);
ylim(axC2, [-pi, pi]);
xticks(axC2, harmonicOrders);
xticklabels(axC2, harmonicLabels);

piChar = char(960);
yticks(axC2, [-pi, -pi/2, 0, pi/2, pi]);
yticklabels(axC2, {['-' piChar], ['-' piChar '/2'], '0', [piChar '/2'], piChar});

set(axC2, 'FontName', 'Times New Roman', 'FontSize', fontSizeTick, ...
    'LineWidth', 0.55, 'TickDir', 'in', 'Layer', 'top', ...
    'GridAlpha', 0.18, 'MinorGridAlpha', 0.10);

legC2 = legend(axC2, [hPhaseM, hPhaseF, hPhaseS], {'MMF-permeance', 'FEM', 'SDM'}, ...
    'Location', 'southwest', 'Orientation', 'vertical', 'Box', 'on', ...
    'FontName', 'Times New Roman', 'FontSize', fontSizeLeg);
set(legC2, 'Color', 'w', 'EdgeColor', [0.35, 0.35, 0.35], 'LineWidth', 0.45);
legC2.ItemTokenSize = [6, 4];

%% =====================================================
% 5. 图片导出 (仅保存 SVG 到 figure_sanzhong 文件夹)
% ======================================================
outputDir = 'figure_sanzhong';
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

outputSvgCombined = fullfile(outputDir, sprintf('j%d_IEEE_3groups_88x38mm.svg', j));
print(figCombined, outputSvgCombined, '-dsvg', '-painters');

fprintf('图像生成完成！SVG 图片已保存至: %s\n', outputSvgCombined);

%% =====================================================
% 局部辅助函数
% ======================================================
function phi = wrap_to_pi_local(phi)
phi = mod(phi + pi, 2*pi) - pi;
end

function [phaseSin, amp] = get_raw_fft_phase(t_sec, y, targetFreqs)
N = length(t_sec);
dt = (t_sec(end) - t_sec(1)) / (N - 1);
fs = 1 / dt;
df = fs / N;

Y = fft(y - mean(y)) / N;

ampSpec = abs(Y(1:floor(N/2)+1));
ampSpec(2:end-1) = 2 * ampSpec(2:end-1);

phaseSin = zeros(size(targetFreqs));
amp = zeros(size(targetFreqs));

for k = 1:length(targetFreqs)
    idx = round(targetFreqs(k) / df) + 1;
    if idx <= floor(N/2) + 1
        amp(k) = ampSpec(idx);
        phaseSin(k) = wrap_to_pi_local(angle(Y(idx)) + pi/2);
    else
        amp(k) = 0;
        phaseSin(k) = NaN;
    end
end
end