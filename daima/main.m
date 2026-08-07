%%%%偏心磁极平行充磁，选顺时针为正方向。采用双坐标系的思想，但在计算过程弄中不区分坐标系的影响。

%当B-H曲线为线性时，J=Hc。此时永磁体用磁导率为真空磁导率的空气代替。

%该程序可实现空载+电枢反应+负载
%本代码进行优化。
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%下面对各个函数进行简要说明%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%fin,是在求B02i时的那个f(m,i);gin是在求B02i时的那个g(m,i)[这个m就是谐波次数]
%fkin,实在求An2i时的那个f(n,m,i);gkin,实在求An2i时的那个g(n,m,i)[注意这里面只有m不等于En的情况，并且它不是化简最后的结果]
%Xn就是运用完P和E之后的那个Xn
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%现在要进行说明的是其中的一些矩阵不需要重复的计算
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc,clear;
tic; % 开启计时器

%%计算半周期性边界条件，只计算一个极。
%%%导入永磁体正弦削极
load('coordinate.mat') %下载永磁体上圆弧的xy坐标，这里单位是mm,只有半个极
hmin=0.00139765;%永磁体最小厚度，针对这一磁极形状
[sin_hang,sin_lie]=size(coordinate);%面电流分块数，半个极   返回的是coordinate的行数和列数
%%%需要修改的数据
%%半径定义
Rr =0.052;  %转子外半径
Rs =0.06;  %定子内半径
Rsb =0.105;   %定子槽外半径
R_B = 0.05885; %气隙径向磁密所在的半径
lef = 0.25;   %定子铁心长度
%%其他基础数据
phase = 6;
Ns= 48; %%定子槽数
p = 4;  %极对数
q = Ns / (2*phase*p);
u0=4*pi*10^(-7);  %物理常数，真空磁导率
bsa=4.8/(Rs*1000);  %槽宽所对应的角度，单位是弧度.这里是根据有限元模型来定的，有限元模型里每个槽宽是4.8mm，定子内圆半径是60mm(主要是因为扇形槽扇形槽最大的特点是槽宽角 bsa 在任何半径上都是一个恒定值)，所以bsa=4.8/60
ap = 0.95;%极弧系数
Hc=798268*1.035*1; %永磁体的矫顽力
L=0.250;%电机轴向长度
r=0.05885;%r决定了在哪一个圆周的径向磁密，一般选气隙中心线位置处半径。
c_torque=1/u0*L*r^2;%转矩系数
%电枢信息
N1=52;%每槽线圈匝数
N2 = 52;%每槽线圈匝数
aa=2;%并联支路数
fN=40;%频率
speed=60*fN/p;
N_per_p=104;%每相串联总匝数
im=23.97/aa*0;%绕组支路电流幅值
S=(bsa/2)*(Rsb^2-Rs^2);%槽内面积，扇形面积求解(扇形面积公式1/2*alpha*r^2)，再做差
c_EMF=L*N2/S;%反电势系数
%%%%%%%%%%%%%%%通过参数的选择来确定是周期边界条件还是半周期边界条件%%%%%%%%%%%%%%%
period=0;
alphad = 13.5;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%再引入周期性边界条件和半周期性边界条件的参数%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if period == 1
    c = p;
    ct = p;
    k_factor = 1;
elseif period == 0
    c=1;
    ct=1;
    k_factor=1;
elseif period == 0.5
    c = p;
    ct = 2*p;
    k_factor = 0.5;
end
%%谐波次数
m = 250*(ct/c);%%气隙谐波次数
n = 3;  %%槽内谐波次数

max_idx = c*m/ct;
step_period = ct/c;

t1 = clock;

%求解等效面电流
o1=pi/p/2*ap;%永磁体下圆弧左侧初始角度，弧度制，与全局极坐标系重合.
o2=-pi/p/2*ap;
step_o=72;%剖分点数
n1=(o1-o2)/step_o; %计算步长1


%%永磁体下圆弧计算，只计算半个圆弧
ic1 = [];
a1 = [];
qeta1 = [];
for b1 = o1:-n1:0+n1
    x11 = Rr * sin(b1); %圆弧第一个点的横坐标
    y11 = Rr * cos(b1); %圆弧第一个点的纵坐标
    x12 = Rr * sin(b1-n1); %圆弧第二个点的横坐标
    y12 = Rr * cos(b1-n1); %圆弧第二个点的纵坐标
    L1 = (y12 - y11); %一定是负的
    ic1 = [ic1,-Hc*L1]; %等效面电流，注意这里取符号(因为L1是负的，但等效电流是正的，所以要取负号);
    a1 = [a1,Rr]; %求半径
    qeta1 = [qeta1,((b1)+(b1-n1))/2]; %求每一段等效面电流所在的角度，其实就是两边的角度相加除2
end
result1 = [ic1;a1;qeta1]; %%永磁体下圆弧的等效面电流求解完成



%%永磁体上圆弧计算，只计算半个圆弧
ic2 = [];
a2 = [];
qeta2 = [];
xx = coordinate(:,1);
yy = coordinate(:,2);
for b2 = 1:sin_hang-1
    x21 = xx(b2); %圆弧第一个点的横坐标
    y21 = yy(b2); %圆弧第一个点的纵坐标
    x22 = xx(b2+1); %圆弧第二个点的横坐标
    y22 = yy(b2+1); %圆弧第二个点的纵坐标
    xk = (x21+x22)/2;
    yk = (y21+y22)/2;
    rk = sqrt(xk^2+yk^2)/1000; %求解半径单位变成m
    theta1 = atan(xk/yk); %所在角度
    ic2 = [ic2,(Hc*(y21-y22))/1000]; %等效面电流(纵坐标在增大，且电流也是负的，故无需加负号)单位变成m
    a2 = [a2,rk];%半径
    qeta2 = [qeta2,theta1];%角度
end
result2 = [ic2;a2;qeta2]; %%永磁体上圆弧的等效面电流求解完成

%%%计算两侧的等效面电流
ic3 = [];
a3 = [];
qeta3 = [];
tt1 = 1; %分块数
for b3 = 1:tt1
    r3 = Rr+((2*b3-1)/2)*(hmin/tt1);
    a3 = [a3,r3];
    ic3 = [ic3 , Hc * ((hmin/tt1) * cos(o1))];
    qeta3 = [qeta3,o1];
end
result3 = [ic3;a3;qeta3];
result = [result1 , result2 ,result3];
if abs(alphad*100-round(alphad*100)) < 1e-9
    angle_tag = sprintf('%d',round(alphad*100));
else
    angle_tag = sprintf('%d',round(alphad*1000));
end
fault_var_name = ['resultad',angle_tag];
fault_file = fullfile( ...
    'resultad_output', ...
    [fault_var_name,'.mat']);
fault_data = load(fault_file);
result_fault = fault_data.(fault_var_name);
ic = result(1,:);
a = result(2,:);
qeta = result(3,:);
[ic_hang,v] = size(result);
cilian_1 = 0;
cilian_A = 0;
cilian_X = 0;
uu=1441;%取37,保证每个位置的间隔是2.5°(90/36=2.5)
%Torque=zeros(uu,1);%不同位置的数据(生成了一个37行一列的矩阵，用来存放每个点的数据)

deta1=linspace(0,360*pi/180,uu); %求每一个位置处的磁链，求了50个位置处的磁链(我认为这里的90是机械角度，这里走了90°，那么电角度走了360°)

%%在这里我们将保留每一个位置的磁密
theta_point = length(-pi/8:0.001:2*pi-pi/8);
%通过建立两个二维大矩阵来保留所有位置的磁密，通过设定行数为uu(每个位置),列数是每一个位置所对应的theta_point的点的磁密
Bzr_matrix = zeros(uu,theta_point);
Btr_matrix = zeros(uu,theta_point);
sumci = zeros(uu,1);
% A相在48槽8极下的空间分布槽号与对应的磁场正负极性（提前在循环外定义好）
A_slots = [10, 16, 22, 28, 34, 40, 46, 4];
A_signs = [1, -1,  1, -1,  1, -1,  1, -1];

%预计算矩阵(由于fmi、gmi、fnmi、gnmi只与谐波次数和槽数有关，和转子位置以及永磁体分块无关，故可以在进入主循环前先计算出来)
fmi = zeros(c*m/ct,Ns/ct);
gmi = zeros(c*m/ct,Ns/ct);
for cl = 1:step_period:c*m/ct
    for cm = 1:Ns/ct
        fmi(cl,cm) = fin_cycle(cl*ct*k_factor,cm);
        gmi(cl,cm) = gin_cycle(cl*ct*k_factor,cm);
    end
end
%%%%%fmi的行数是c*m/ct，列数是Ns/ct
%%%%%gmi的行数是c*m/ct，列数是Ns/ct

fnmi = zeros(c*m/ct,n*Ns/ct);
gnmi = zeros(c*m/ct,n*Ns/ct);
for cp = 1:Ns/ct
    for cq = 1:step_period:c*m/ct
        for cr = 1: n
            fnmi(cq,(cp-1)*n + cr) = fkin_cycle(cr,cq*ct*k_factor,cp);
            gnmi(cq,(cp-1)*n + cr) = gkin_cycle(cr,cq*ct*k_factor,cp);
        end
    end
end
%%%%%fnmi的行数是c*m/ct,列数是n*Ns/ct
%%%%%gnmi的行数是c*m/ct,列数是n*Ns/ct
%%%%下面进行K系数矩阵的求解
%%%k13和k23(c*m/ct,nNs/ct)
Kh1 = zeros(1,n);
for cf=1:n
    en=cf*pi/bsa;
    Kh1(cf)=(en/Rs)*(En(Rs,Rsb,en)/Pn(Rs,Rsb,en));
end
%kh1的行数是1，列数是n
kh2 = diag(repmat(Kh1,1,Ns/ct));  %%%出来的是nNs/ct*nNs/ct的矩阵
k13 = -ct * (fnmi * kh2)/pi;
k23 = -ct * (gnmi * kh2)/pi;      %%出来的是c*m/ct*nNs/ct
%%%k31和k32(nNs/ct*cm/ct)
kh3 = zeros(c*m/ct);
for cu = 1:ct/c:c*m/ct
    kh3(cu,cu) = (Rs/(cu*ct*k_factor)) * (Pn(Rs,Rr,cu*ct*k_factor)) / (En(Rs,Rr,cu*ct*k_factor)) ;
end
k31 = -((kh3 * fnmi) * (2/bsa))'; %%出来的是(cm/ct*cm/ct) * (c*m/ct * n*Ns/ct) = (cm/ct*nNs/ct)
k32 = -((kh3 * gnmi) * (2/bsa))';
k41 = -((kh3 * fmi) * (1/bsa))';
k42 = -((kh3 * gmi) * (1/bsa))';
% 一次性拼接好总矩阵 K
K = [eye(c*m/ct),     zeros(c*m/ct),   k13,        zeros(c*m/ct,Ns/ct);
    zeros(c*m/ct),   eye(c*m/ct),     k23,        zeros(c*m/ct,Ns/ct);
    k31,        k32,        eye(n*Ns/ct),  zeros(n*Ns/ct,Ns/ct);
    k41,        k42,        zeros(Ns/ct,n*Ns/ct), eye(Ns/ct)];
%可对K矩阵进行LU分解，即讲K矩阵变换为一个下三角矩阵(L)和一个上三角矩阵(U)相乘，这样可大幅度的减少计算
[lower,upper] = lu(K);

kkk = [2,3,6,7];
kk1 = numel(kkk);
%开始循环求解

for sj = 1:kk1
    xx = kkk(sj);
    for ci = 1:uu  %%多步
        %for ci = 1   %%单步
        fprintf("-------------------------转子目前转到%.4f角度了-------------------------\n",deta1(ci) *180/pi);
        theta_0 = (67.5) * pi / 180;
        %theta_0 = (0) * pi /180;
        deta = deta1(ci)+theta_0;
        cilian_AA = 0;
        Bzr_step = zeros(1, theta_point);
        Btr_step = zeros(1, theta_point);
        Bzr_slot = zeros(1, theta_point);
        Btr_slot = zeros(1, theta_point);
        An2i_slot_total = zeros(n*Ns/ct,1);
        B02i_slot_total = zeros(Ns/ct,1);
        An2i_PM_total = zeros(n*Ns/ct,1);
        B02i_PM_total = zeros(Ns/ct,1);
        %求槽内电流密度Ji
        Ca = im * N1;
        theta_e = deta * p;
        gamma = theta_e + pi/2;
        
        i1N = Ca * cos(gamma);
        i2N = Ca * cos(gamma - 30*pi/180);
        i3N = Ca * cos(gamma - 120*pi/180);
        i4N = Ca * cos(gamma - 150*pi/180);
        i5N = Ca * cos(gamma - 240*pi/180);
        i6N = Ca * cos(gamma - 270*pi/180);
        
        i1P=-i1N;%电流流出纸面的，为负
        i2P=-i2N;
        i3P=-i3N;
        i4P=-i4N;
        i5P=-i5N;
        i6P=-i6N;
        
        %求电流密度Ji
        j1 = [i6N;i5N;i2P;i1P;i4N;i3N];%这里调绕组的位置，让绕组的放置位置与有限元对应，第6相放在第一个槽，这刚好与有限元结果对应
        j2 = -j1;
        if period == 1
            Ji = [j1;j2]/S;
        elseif period == 0
            Ji = [j1;j2;j1;j2;j1;j2;j1;j2]/S;
        elseif period == 0.5
            Ji = j1/S;
        end
        
        %Ji=[j1;j2;j1;j2;j1;j2;j1;j2]/S;%48个槽，为Ns*1矩阵，电流相应位置这一极下为正，下一极下则反
        %首先求解Y1，Y2
        %系数求解
        ky1 = ct * u0 * (Rsb^2/Rs-Rs) / (2*pi);
        %y1,y2求解
        Y1_slot = (ky1 * fmi * Ji);
        Y2_slot = (ky1 * gmi * Ji);
        %%%因为电枢反应只有一次，故需要先求解
        Y_slot = [Y1_slot;Y2_slot;zeros(n*Ns/ct,1);zeros(Ns/ct,1)];
        X_slot = upper \ (lower \ Y_slot);
        Am_slot = X_slot(1:c*m/ct);
        Cm_slot = X_slot(c*m/ct+1:2*c*m/ct);
        An2i_slot_cycle = X_slot(2*c*m/ct+1:2*c*m/ct+n*Ns/ct);
        B02i_slot_cycle = X_slot(2*c*m/ct+n*Ns/ct+1:end);
        theta2 = -pi/8:0.001:2*pi-pi/8;
        Bzr_slot = Bzr_slot+Brg_cycle(Am_slot,Cm_slot,theta2,c*m/ct,0,1,1,1,0,ct,k_factor);%%因为只算定子产生的，与永磁体无关，故直接让面电流为0，其他的随便传就行
        Btr_slot = Btr_slot+Bog_cycle(Am_slot,Cm_slot,theta2,c*m/ct,0,1,1,1,0,ct,k_factor);
        
        An2i_PM_cycle = zeros(n*Ns/ct,1);
        B02i_PM_cycle = zeros(Ns/ct,1);
        Bzr_PM = zeros(1,theta_point);
        Btr_PM = zeros(1,theta_point);
        
        %%%下面进行永磁体的解
        for cj = 1:2*p / ct
            % if cj == 1
            %     result_fault()
            %     %result_current = result_fault;
            % else
            %     result_current = result;
            % end
            % ic    = result_current(1,:);
            % a     = result_current(2,:);
            % qeta  = result_current(3,:);
            % [~,v] = size(result_current);
            if cj == xx
                ic = zeros(1,v);
                
            else
                
                ic = result(1,:);
            end
            for ck = 1:v
                %y3,y4求解
                Xn1 = zeros(1,c*m/ct);
                Xn2 = zeros(1,c*m/ct);
                % 第 cj 个磁极的中心机械角。qeta(ck) 始终保留为
                % 单个磁极局部坐标中的等效电流位置。
                pole_center = (cj-1)*(pi/p);
                beta = deta + pole_center;
                
                for cs = 1:step_period:max_idx
                    k = cs*ct*k_factor;
                    
                    % Xn_cycle 内部的 (-1)^(cj-1) 只负责相邻 N/S 极
                    % 的磁化方向交替；磁极空间位置由 beta 负责。
                    Xn_base = Xn_cycle( ...
                        Rs,cs,ic(ck),a(ck),cj,ct*k_factor,k_factor);
                    
                    local_shape = sin(k*qeta(ck));
                    
                    Xn1(1,cs) = Xn_base*local_shape*cos(k*beta);
                    Xn2(1,cs) = Xn_base*local_shape*sin(k*beta);
                end
                %%%%%Xn1和Xn2的行数是1，列数是cm/ct
                Y3 = (2/bsa) * (Xn1*gnmi - Xn2*fnmi);
                Y4 = (1/bsa) * (Xn1*gmi - Xn2*fmi);
                Y3 = Y3';
                Y4 = Y4';
                %%%Y矩阵已全部求解完成
                %列写Y矩阵
                Y_PM = [zeros(c*m/ct,1);zeros(c*m/ct,1);Y3;Y4];
                %求解X矩阵
                X_PM = upper \ (lower \ Y_PM);
                %%开始求解系数
                Am_PM   = X_PM(1:c*m/ct);
                Cm_PM   = X_PM(c*m/ct+1:2*c*m/ct);
                An2i_PM = X_PM(2*c*m/ct+1:2*c*m/ct+n*Ns/ct);
                B02i_PM = X_PM(2*c*m/ct+n*Ns/ct+1 : end);
                
                An2i_PM_cycle = An2i_PM_cycle + An2i_PM;
                B02i_PM_cycle = B02i_PM_cycle + B02i_PM;
                %%%现进行求解径向磁密和切向磁密(由永磁体的解);
                % 与上面的边界源项保持完全一致：
                % qeta 传局部角度，beta 传磁极中心角+转子转角。
                Bzr1_PM = Brg_cycle( ...
                    Am_PM,Cm_PM,theta2,c*m/ct, ...
                    ic(ck),a(ck),qeta(ck),cj,beta,ct,k_factor);
                Bzr_PM = Bzr_PM + Bzr1_PM*ct ;
                Btr1_PM = Bog_cycle( ...
                    Am_PM,Cm_PM,theta2,c*m/ct, ...
                    ic(ck),a(ck),qeta(ck),cj,beta,ct,k_factor);
                Btr_PM = Btr_PM + Btr1_PM*ct ;
                fprintf("第%.4f列面电流已求解完成\n",ck);
            end
            fprintf("-------------------------第%.4f块磁极已全部求解完成-------------------------\n",cj);
        end
        %%%%六相磁链计算
        Bzr_step = Bzr_slot + Bzr_PM;
        Btr_step = Btr_slot + Btr_PM;
        Bzr_matrix(ci, :) = Bzr_step;
        Btr_matrix(ci, :) = Btr_step;
        
        if period == 0.5
            An2i_slot_total = [An2i_slot_cycle;-An2i_slot_cycle;An2i_slot_cycle;-An2i_slot_cycle;An2i_slot_cycle;-An2i_slot_cycle;An2i_slot_cycle;-An2i_slot_cycle];
            B02i_slot_total = [B02i_slot_cycle;-B02i_slot_cycle;B02i_slot_cycle;-B02i_slot_cycle;B02i_slot_cycle;-B02i_slot_cycle;B02i_slot_cycle;-B02i_slot_cycle];
            An2i_PM_total = [An2i_PM_cycle*ct;-An2i_PM_cycle*ct;An2i_PM_cycle*ct;-An2i_PM_cycle*ct;An2i_PM_cycle*ct;-An2i_PM_cycle*ct;An2i_PM_cycle*ct;-An2i_PM_cycle*ct];
            B02i_PM_total = [B02i_PM_cycle*ct;-B02i_PM_cycle*ct;B02i_PM_cycle*ct;-B02i_PM_cycle*ct;B02i_PM_cycle*ct;-B02i_PM_cycle*ct;B02i_PM_cycle*ct;-B02i_PM_cycle*ct];
        else
            An2i_slot_total = repmat(An2i_slot_cycle, ct, 1);
            B02i_slot_total = repmat(B02i_slot_cycle, ct, 1);
            An2i_PM_total   = repmat(An2i_PM_cycle*ct, ct, 1);
            B02i_PM_total   = repmat(B02i_PM_cycle*ct, ct, 1);
        end
        Bzr_matrix(ci, :) = Bzr_step;
        Btr_matrix(ci, :) = Btr_step;
        cilian_total = 0;
        for cz = 1:8
            cilian_slot = A_slots(cz);
            cilian_sign = A_signs(cz);
            cilian_A_slot = AitF(An2i_slot_total,B02i_slot_total,cilian_slot,n);
            cilian_A_PM = AitF(An2i_PM_total,B02i_PM_total,cilian_slot,n);
            cilian_total = cilian_total + cilian_sign * (cilian_A_slot+cilian_A_PM);
        end
        sumci(ci) = (cilian_total*c_EMF) / aa;
        fprintf("当前磁链的值为:%.2f\n",sumci(ci));
    end
    
    [time_probe, EMF_probe] = searchemf(Bzr_matrix, theta2, deta1, speed, p, lef, R_B, alphad,xx);
    
    
end
%%%找到想看的第多少的角度
theta3 = -pi/8:0.001:2*pi-pi/8;
target_angle_deg = 0;
target_angle_rad = target_angle_deg * pi / 180;
select_step = find(abs(deta1 - target_angle_rad) < 1e-5, 1);%%%因为存在pi，所以可能会存在误差，，故需要考虑这些误差
Bzrn = Bzr_matrix(select_step, 1:theta_point);
Btrn = Btr_matrix(select_step, 1:theta_point);
Torque = c_torque*trapz(theta3,Bzrn.*Btrn);
fprintf("平均转矩为%.4f\n",Torque);
%%对空载磁链进行求导，以求解空载反电动势
sumci_col = sumci(:);
Electrical_Angle_rad = deta1(:) * p;

lo_points = length(sumci_col);
d_theta   = Electrical_Angle_rad(2) - Electrical_Angle_rad(1);
omega_e   = 2 * pi * fN;


EMF_A = zeros(lo_points, 1);


EMF_A(1) = omega_e * (sumci_col(2) - sumci_col(lo_points-1)) / (2 * d_theta);

for idx = 2 : lo_points-1
    EMF_A(idx) =  omega_e * (sumci_col(idx+1) - sumci_col(idx-1)) / (2 * d_theta);
end

EMF_A(lo_points) = EMF_A(1);

elapsed_time = toc;
%% 探测线圈反电动势：一次函数调用完成计算并保存CSV

fprintf('程序运行总耗时：约 %.2f 分钟\n',  elapsed_time/60);

fig_position = [2, 2, 8, 6];

% 第一幅图：径向磁密 Bzrn
figure(1);
set(gcf, 'Units', 'centimeters', 'Position', fig_position); % 设置窗口大小为 6x8 cm
plot(theta3*180/pi, Bzrn, 'color', [0.5412, 0.1682, 0.8863], 'linewidth', 2.5);
title('径向空气隙磁密 Br');
xlabel('机械角度 (deg)');
ylabel('磁密 (T)');
xlim([min(theta3*180/pi),max(theta3*180/pi)]);
grid on;

% 第二幅图：切向磁密 Btrn
figure(2);
set(gcf, 'Units', 'centimeters', 'Position', fig_position); % 设置窗口大小为 6x8 cm
plot(theta3*180/pi, Btrn, 'color', [0.1176, 0.5647, 1.0000], 'linewidth', 2.5);
title('切向空气隙磁密 Bt');
xlabel('机械角度 (deg)');
ylabel('磁密 (T)');
xlim([min(theta3*180/pi),max(theta3*180/pi)]);
grid on;

% 第三幅图：空载磁链sumci;
figure(3);
set(gcf, 'Units', 'centimeters', 'Position', fig_position); % 设置窗口大小为 6x8 cm
plot(deta1*180*p/pi,sumci,'color','b','linewidth',2.5);
title('空载磁链');
xlabel('电角度 (deg)');
ylabel('磁链 (WB)');
xlim([0,max(deta1*180*p/pi)]);
grid on;

% 第四幅图：空载反电动势EMF;
figure(4);
set(gcf, 'Units', 'centimeters', 'Position', fig_position); % 设置窗口大小为 6x8 cm
plot(deta1*180*p/pi,EMF_A,'color','r','linewidth',2.5);
title('空载反电动势');
xlabel('电角度 (deg)');
ylabel('反电动势 (V)');
xlim([0,max(deta1*180*p/pi)]);
grid on;


figure;
set(gcf,'Units','centimeters','Position',[2,2,12,6]);
plot(time_probe,EMF_probe,'LineWidth',1.2);
xlabel('Time (s)','FontName','Times New Roman','FontSize',10);
ylabel('Back EMF (V)','FontName','Times New Roman','FontSize',10);
set(gca,'FontName','Times New Roman','FontSize',10);
xlim([time_probe(1),time_probe(end)]);
box on;
grid on;
