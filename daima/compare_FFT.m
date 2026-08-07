clc,clear,close all;

alphad =6.75;

exportSvgFlag = true;

exportFolder = '../figure_compare_FFT';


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
volate_fem = fem_data(:,2);

sdm_data = readmatrix(csvfile2);
time_sdm = sdm_data(:,1);

volate_sdm = sdm_data(:,3);



femVoltageScale = detect_fem_voltage_scale(csvfile1);
volate_fem = volate_fem*femVoltageScale;


time_sdm = time_sdm*1000;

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


Tm_ms = min(time_fem(end),time_sdm(end));

if Tm_ms <= 0
    error('无法从 CSV 数据中获得有效的机械周期。');
end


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

%% 6. 对 FEM 和 SDM 波形进行 FFT
% 一个机械周期为 100 ms，因此频率分辨率为 10 Hz。
% 对于 p = 4 的电机，电气基频为 40 Hz，
% 1/4、1/2、3/4、...、2 次谐波对应 10、20、30、...、80 Hz。
p = 4;
Nfft = Nalign;
dt_s = (time_common(2)-time_common(1))*1e-3;
fs = 1/dt_s;
df = fs/Nfft;

% 去掉直流分量。这里取完整机械周期，不加窗，避免窗函数改变幅值。
fem_fft_input = fem_uniform-mean(fem_uniform);
sdm_fft_input = sdm_aligned-mean(sdm_aligned);

Y_fem = fft(fem_fft_input,Nfft);
Y_sdm = fft(sdm_fft_input,Nfft);

% 双边幅值谱
P2_fem = abs(Y_fem/Nfft);
P2_sdm = abs(Y_sdm/Nfft);

% 单边幅值谱
P1_fem = P2_fem(1:Nfft/2+1);
P1_sdm = P2_sdm(1:Nfft/2+1);

P1_fem(2:end-1) = 2*P1_fem(2:end-1);
P1_sdm(2:end-1) = 2*P1_sdm(2:end-1);

freq = (0:Nfft/2).'*df;

% 需要提取的谐波阶次
harmonicOrder = [1/4,1/2,3/4,1,5/4,3/2,7/4,2];
harmonicLabel = {'1/4','1/2','3/4','1','5/4','3/2','7/4','2'};

% 根据机械周期计算电气基频
fm = 1/(Tm_ms*1e-3);
f1 = p*fm;
targetFrequency = harmonicOrder*f1;

amp_sdm = zeros(size(harmonicOrder));
amp_fem = zeros(size(harmonicOrder));
actualFrequency = zeros(size(harmonicOrder));

for k = 1:numel(harmonicOrder)
    [~,idx] = min(abs(freq-targetFrequency(k)));
    amp_sdm(k) = P1_sdm(idx);
    amp_fem(k) = P1_fem(idx);
    actualFrequency(k) = freq(idx);
end

%% 7. 绘制 FEM-SDM 分组柱状图（调整为半栏尺寸）
% 宽度设置为单栏宽度的一半（约 4.30 cm）
figureWidth_cm  = 4.30;
figureHeight_cm = 3.60;

% 适当微调字号适应小图
fontSizeTick   = 6.5;
fontSizeLabel  = 7.0;
fontSizeLegend = 6.0;

blueColor   = [0.0000,0.4470,0.7410];
orangeColor = [0.8500,0.3250,0.0980];

figFFT = figure(...
    'Color','w',...
    'Renderer','painters',...
    'Units','centimeters',...
    'Position',[2,2,figureWidth_cm,figureHeight_cm],...
    'PaperUnits','centimeters',...
    'PaperPositionMode','manual',...
    'PaperPosition',[0,0,figureWidth_cm,figureHeight_cm],...
    'PaperSize',[figureWidth_cm,figureHeight_cm],...
    'InvertHardcopy','off');

% 调整坐标轴在小图中的位置 [left, bottom, width, height]
axFFT = axes(figFFT,...
    'Units','normalized',...
    'Position',[0.19,0.25,0.78,0.58]);

hold(axFFT,'on');
box(axFFT,'on');
grid(axFFT,'on');

% 每一行对应一个谐波阶次；两列分别为 SDM 和 FEM。
barData = [amp_sdm(:),amp_fem(:)];
barHandle = bar(axFFT,barData,'grouped','BarWidth',0.82);

barHandle(1).FaceColor = blueColor;
barHandle(1).EdgeColor = 'k';
barHandle(1).LineWidth = 0.5;
barHandle(1).DisplayName = 'SDM';

barHandle(2).FaceColor = orangeColor;
barHandle(2).EdgeColor = 'k';
barHandle(2).LineWidth = 0.5;
barHandle(2).DisplayName = 'FEM';

xlim(axFFT,[0.45,numel(harmonicOrder)+0.55]);
xticks(axFFT,1:numel(harmonicOrder));
xticklabels(axFFT,harmonicLabel);

% 根据当前角度的数据自动设置统一、留有标注空间的纵坐标范围。
maxAmplitude = max(barData,[],'all');
if maxAmplitude <= 0
    maxAmplitude = 1;
end
yUpper = 1.06*maxAmplitude;
ylim(axFFT,[0,yUpper]);

xlabel(axFFT,'Harmonic order',...
    'FontName','Times New Roman',...
    'FontSize',fontSizeLabel,...
    'Interpreter','none');

ylabel(axFFT,'Amplitude (V)',...
    'FontName','Times New Roman',...
    'FontSize',fontSizeLabel,...
    'Interpreter','none');

set(axFFT,...
    'FontName','Times New Roman',...
    'FontSize',fontSizeTick,...
    'FontAngle','normal',...
    'TickLabelInterpreter','none',...
    'LineWidth',0.60,...
    'TickDir','in',...
    'TickLength',[0.015,0.015],...
    'Layer','top',...
    'GridAlpha',0.20,...
    'MinorGridAlpha',0.08);

% 与原图一致，以 V 为单位并显示 ×10^{-3}。
axFFT.YAxis.Exponent = -3;

legendHandle = legend(axFFT,...
    'Location','northeast',...
    'Orientation','vertical',...
    'FontName','Times New Roman',...
    'FontSize',fontSizeLegend,...
    'Interpreter','none',...
    'Box','on');

try
    % 缩小图例里的线条/图标大小，避免遮挡
    legendHandle.ItemTokenSize = [8,4];
catch
    % 较旧 MATLAB 版本可能不支持 ItemTokenSize。
end

angleText = num2str(alphad,'%g');


%% 8. 导出 SVG
if exportSvgFlag
    scriptFolder = fileparts(mfilename('fullpath'));
    
    if isempty(scriptFolder)
        scriptFolder = pwd;
    end
    
    exportFolderPath = fullfile(scriptFolder,exportFolder);
    
    if ~exist(exportFolderPath,'dir')
        mkdir(exportFolderPath);
    end
    
    outputSvg = fullfile(exportFolderPath,...
        ['compare_fft_femandsdm_alphad_',string2,'.svg']);
    
    print(figFFT,outputSvg,'-dsvg','-painters');
end

%% 9. 在命令行显示 FFT 结果
fprintf('\n====================================================\n');
fprintf('Demagnetization angle = %.3f deg\n',alphad);
fprintf('Frequency resolution  = %.6f Hz\n',df);
fprintf('Electrical frequency  = %.6f Hz\n',f1);
fprintf('SDM polarity factor   = %+d\n',sdmSignFactor);
fprintf('SDM time shift         = %.6f ms\n',shiftTime_ms);
fprintf('Alignment correlation = %.8f\n',alignedCorrelation);

fprintf('\nHharmonic     Frequency      SDM amplitude      FEM amplitude\n');
fprintf('------------------------------------------------------------\n');
for k = 1:numel(harmonicOrder)
    fprintf('%-8s     %7.2f Hz      %11.6f V      %11.6f V\n',...
        harmonicLabel{k},actualFrequency(k),amp_sdm(k),amp_fem(k));
end

fprintf('\nSDM A(1/4)/A(3/4) = %.8f\n',amp_sdm(1)/amp_sdm(3));
fprintf('FEM A(1/4)/A(3/4) = %.8f\n',amp_fem(1)/amp_fem(3));

if exportSvgFlag
    fprintf('Exported SVG file     = %s\n',outputSvg);
else
    fprintf('The FFT figure is displayed only and is not exported.\n');
end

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