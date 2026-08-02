function [q]=gkin_cycle(k,n,i)

bsa=4.8/60;%槽宽 rad
Ns=48;%定子槽数目
% oi=-bsa/2+(2*pi/Ns)*(i-1);
oi=(2*pi/Ns)*(i-1);%以第一个槽的中心线为坐标原点，oi为磁极中心线与第i个槽中心线的夹角
tk=k*pi/bsa;
if n ~= tk
    q=-1/2*(cos(n*(oi+bsa/2)+tk*bsa)/(n+tk)+cos(n*(oi+bsa/2)-tk*bsa)/(n-tk)-(cos(n*(oi-bsa/2))/(n+tk)+cos(n*(oi-bsa/2))/(n-tk)));
else
    q = (1/2) * bsa * sin(n*(oi - (1/2)*bsa));
end
end