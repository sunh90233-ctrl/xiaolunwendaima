%% yuchuli.m
% 生成局部失磁后的等效面电流文件。
%
% 重要说明：
% 原程序直接重新建立一个缩短后的完整永磁体。由于新侧边电流的
% 几何半径与主程序中的Rr不一致，会额外引入非局部磁场分量，
% 从而使探测线圈反电动势出现宽平台，并导致1/4次谐波低于3/4次谐波。
%
% 本程序采用线性叠加：
%   故障永磁体 = 健康永磁体 - 两侧失磁楔形区域。
% 失磁楔形区域关于磁极中心线对称，因此仍可直接使用主程序现有的
% “成对等效电流”求解公式，无需修改Xn_cycle、Brg_cycle等函数。

clc;
clear;
close all;

%% 1. 用户设置
coordinateFile = 'coordinate.mat';
outputFolder = 'resultad_output';

alpha_d_list = [ ...
    2.25, 4.50, 6.75, 9.00, ...
    11.25, 13.50, 18.00, 21.375 ...
    ];

% 每个单侧失磁楔形区域的内、外边界剖分数。
% 36段足以描述2.25°失磁，同时与健康磁极下圆弧半边剖分数一致。
N_demag_inner = 36;
N_demag_outer = 36;

drawCheckFigure = true;

%% 2. 参数：必须与main.m保持一致
p = 4;
ap = 0.95;
Rr = 0.052;
hmin = 0.00139765;
Hc = 798268 * 1.035;
step_o = 72;

theta_pm = pi/(2*p)*ap;
theta_pm_deg = theta_pm*180/pi;

%% 3. 读取永磁体上表面坐标
if ~isfile(coordinateFile)
    error('找不到文件：%s',coordinateFile);
end

data = load(coordinateFile);
if ~isfield(data,'coordinate')
    error('%s中没有变量coordinate。',coordinateFile);
end

coordinate = double(data.coordinate);
if size(coordinate,2) ~= 2 || size(coordinate,1) < 2
    error('coordinate必须为N×2矩阵，第1列x(mm)，第2列y(mm)。');
end

% 与main.m保持相同排列：负角度磁极边缘到中心。
if coordinate(1,1) > coordinate(end,1)
    coordinate = flipud(coordinate);
end

if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

%% 4. 完全按照main.m生成健康永磁体result
% 4.1 内圆弧半边
n1 = (2*theta_pm)/step_o;
betaEdge = linspace(theta_pm,0,step_o/2+1);
beta1 = betaEdge(1:end-1);
beta2 = betaEdge(2:end);

yInner1 = Rr*cos(beta1);
yInner2 = Rr*cos(beta2);

ic1 = -Hc*(yInner2-yInner1);
a1 = Rr*ones(size(ic1));
qeta1 = (beta1+beta2)/2;
result1 = [ic1;a1;qeta1];

% 4.2 上表面半边
x1 = coordinate(1:end-1,1);
y1 = coordinate(1:end-1,2);
x2 = coordinate(2:end,1);
y2 = coordinate(2:end,2);

xMid = (x1+x2)/2;
yMid = (y1+y2)/2;

ic2 = (Hc*(y1-y2)/1000).';
a2 = (hypot(xMid,yMid)/1000).';
qeta2 = atan2(xMid,yMid).';
result2 = [ic2;a2;qeta2];

% 4.3 健康磁极原侧边
ic3 = Hc*hmin*cos(theta_pm);
a3 = Rr+hmin/2;
qeta3 = theta_pm;
result3 = [ic3;a3;qeta3];

result = [result1,result2,result3];

%% 5. 构造外表面半径插值函数
% coordinate只有负角度半边。由于健康磁极关于中心线对称，
% 使用绝对角度建立r_out(theta)；同时补入main.m所采用的精确边缘点。
thetaProfile = abs(atan2(coordinate(:,1),coordinate(:,2)));
rProfile = hypot(coordinate(:,1),coordinate(:,2))/1000;

% 改为从中心0到边缘theta_pm递增。
thetaProfile = flipud(thetaProfile(:));
rProfile = flipud(rProfile(:));

% 在磁极边缘补入与main.m侧边一致的点。
thetaProfile = [thetaProfile;theta_pm];
rProfile = [rProfile;Rr+hmin];

[thetaProfile,sortIndex] = sort(thetaProfile);
rProfile = rProfile(sortIndex);

% 去除可能重复的角度点。
[thetaProfile,uniqueIndex] = unique(thetaProfile,'stable');
rProfile = rProfile(uniqueIndex);

%% 6. 批量生成故障文件
summary_alpha = zeros(numel(alpha_d_list),1);
summary_correction_columns = zeros(numel(alpha_d_list),1);
summary_total_columns = zeros(numel(alpha_d_list),1);
summary_cut_angle = zeros(numel(alpha_d_list),1);
summary_cut_thickness = zeros(numel(alpha_d_list),1);

fprintf('\n健康永磁体半极弧角：%.6f°\n',theta_pm_deg);
fprintf('健康result列数：%d\n',size(result,2));
fprintf('开始生成修正后的局部失磁文件……\n\n');

for ii = 1:numel(alpha_d_list)
    alpha_d = alpha_d_list(ii);
    alpha_rad = alpha_d*pi/180;

    if alpha_d < -1e-12 || alpha_d > theta_pm_deg+1e-10
        error('失磁角%.6f°超出0°～%.6f°。',alpha_d,theta_pm_deg);
    end

    theta_cut = theta_pm-alpha_rad;
    if abs(theta_cut) < 1e-12
        theta_cut = 0;
    end

    % alpha_d=theta_pm时，两侧半磁极均失磁，整块磁极等效电流为零。
    if abs(alpha_rad-theta_pm) < 1e-12
        resultad = zeros(3,0);
        correction = -result;
        rCut = interp1(thetaProfile,rProfile,0,'pchip');
    else
        % 只建立正角度一侧的失磁楔形区域。
        % 主求解器会自动将每列解释为关于磁极中心线的一对反向电流，
        % 因而负角度一侧的对称失磁区域自动包含在内。
        wedge = buildPositiveDemagWedge( ...
            theta_cut,theta_pm,Rr,Hc, ...
            thetaProfile,rProfile, ...
            N_demag_inner,N_demag_outer);

        % 从健康永磁体中扣除失磁楔形区域。
        correction = [-wedge(1,:);wedge(2,:);wedge(3,:)];
        resultad = [result,correction];
        rCut = interp1(thetaProfile,rProfile,theta_cut,'pchip');
    end

    tag = makeAngleTag(alpha_d);
    variableName = ['resultad',tag];
    fileName = fullfile(outputFolder,[variableName,'.mat']);

    saveStruct = struct();
    saveStruct.(variableName) = resultad;
    save(fileName,'-struct','saveStruct');

    summary_alpha(ii) = alpha_d;
    summary_correction_columns(ii) = size(correction,2);
    summary_total_columns(ii) = size(resultad,2);
    summary_cut_angle(ii) = theta_cut*180/pi;
    summary_cut_thickness(ii) = (rCut-Rr)*1000;

    fprintf(['失磁角 %8.3f°：切割角 %8.3f°，' ...
        '修正列数 %-3d，总列数 %-3d，切割处厚度 %.6f mm\n'], ...
        alpha_d,theta_cut*180/pi,size(correction,2), ...
        size(resultad,2),(rCut-Rr)*1000);
end

%% 7. 保存汇总
correction_summary = table( ...
    summary_alpha,summary_cut_angle, ...
    summary_correction_columns,summary_total_columns, ...
    summary_cut_thickness, ...
    'VariableNames',{ ...
    'DemagAngle_deg','CutAngle_deg', ...
    'CorrectionColumns','TotalColumns','CutThickness_mm'});

save(fullfile(outputFolder,'generation_summary.mat'),'correction_summary');
writetable(correction_summary, ...
    fullfile(outputFolder,'generation_summary.csv'));

disp(correction_summary);
fprintf('\n文件已保存至：%s\n',fullfile(pwd,outputFolder));

%% 8. 几何检查图
if drawCheckFigure
    figure('Color','w');
    plot(coordinate(:,1),coordinate(:,2),'k.-', ...
        'LineWidth',1,'MarkerSize',8);
    hold on;

    for ii = 1:numel(alpha_d_list)
        alpha_rad = alpha_d_list(ii)*pi/180;
        theta_cut = max(theta_pm-alpha_rad,0);
        rCut = interp1(thetaProfile,rProfile,theta_cut,'pchip');
        xCut = rCut*1000*sin(theta_cut);
        yCut = rCut*1000*cos(theta_cut);

        plot([Rr*1000*sin(theta_cut),xCut], ...
             [Rr*1000*cos(theta_cut),yCut], ...
             '--','LineWidth',0.8);
        text(xCut,yCut,sprintf('  %.3g°',alpha_d_list(ii)), ...
            'FontName','Times New Roman','FontSize',9);
    end

    axis equal;
    grid on;
    box on;
    xlabel('x (mm)','FontName','Times New Roman');
    ylabel('y (mm)','FontName','Times New Roman');
    title('Demagnetized edge regions', ...
        'FontName','Times New Roman');
end

%% 局部函数：建立正角度一侧失磁楔形区域的等效电流
function wedge = buildPositiveDemagWedge( ...
    thetaCut,thetaEdge,Rr,Hc, ...
    thetaProfile,rProfile,NInner,NOuter)

ic = [];
a = [];
qeta = [];

% 1) 内圆弧：从原磁极边缘thetaEdge走向新切割边界thetaCut。
thetaInner = linspace(thetaEdge,thetaCut,NInner+1);
for kk = 1:NInner
    point1 = polarPoint(Rr,thetaInner(kk));
    point2 = polarPoint(Rr,thetaInner(kk+1));
    [icNew,aNew,qetaNew] = segmentCurrent(point1,point2,Hc);
    ic(end+1) = icNew;
    a(end+1) = aNew;
    qeta(end+1) = qetaNew;
end

% 2) 新切割侧边：内圆弧走向外表面。
rCut = interp1(thetaProfile,rProfile,thetaCut,'pchip');
point1 = polarPoint(Rr,thetaCut);
point2 = polarPoint(rCut,thetaCut);
[icNew,aNew,qetaNew] = segmentCurrent(point1,point2,Hc);
ic(end+1) = icNew;
a(end+1) = aNew;
qeta(end+1) = qetaNew;

% 3) 外表面：从新切割边界走向原磁极边缘。
thetaOuter = linspace(thetaCut,thetaEdge,NOuter+1);
for kk = 1:NOuter
    r1 = interp1(thetaProfile,rProfile,thetaOuter(kk),'pchip');
    r2 = interp1(thetaProfile,rProfile,thetaOuter(kk+1),'pchip');
    point1 = polarPoint(r1,thetaOuter(kk));
    point2 = polarPoint(r2,thetaOuter(kk+1));
    [icNew,aNew,qetaNew] = segmentCurrent(point1,point2,Hc);
    ic(end+1) = icNew;
    a(end+1) = aNew;
    qeta(end+1) = qetaNew;
end

% 4) 原磁极边缘侧边：外表面返回内圆弧。
rEdge = interp1(thetaProfile,rProfile,thetaEdge,'pchip');
point1 = polarPoint(rEdge,thetaEdge);
point2 = polarPoint(Rr,thetaEdge);
[icNew,aNew,qetaNew] = segmentCurrent(point1,point2,Hc);
ic(end+1) = icNew;
a(end+1) = aNew;
qeta(end+1) = qetaNew;

wedge = [ic;a;qeta];
end

%% 局部函数：极坐标点转直角坐标，角度以y轴为零点
function point = polarPoint(radius,theta)
point = [radius*sin(theta);radius*cos(theta)];
end

%% 局部函数：一段轮廓的等效线电流
function [ic,a,qeta] = segmentCurrent(point1,point2,Hc)
% 平行充磁且磁化方向沿局部y轴时：Ieq=Hc*(y1-y2)。
ic = Hc*(point1(2)-point2(2));
midPoint = (point1+point2)/2;
a = hypot(midPoint(1),midPoint(2));
qeta = atan2(midPoint(1),midPoint(2));
end

%% 局部函数：文件名角度标签
function tag = makeAngleTag(alpha_d)
if abs(alpha_d) < 1e-12
    tag = '0';
elseif abs(alpha_d*100-round(alpha_d*100)) < 1e-9
    tag = sprintf('%d',round(alpha_d*100));
else
    tag = sprintf('%d',round(alpha_d*1000));
end
end
