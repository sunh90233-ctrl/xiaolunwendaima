function [q]=fkin_cycle(k,n,i)

bsa=4.8/60;%或写成2.674/180*pi
Ns=48;%定子槽数目
% oi=-bsa/2+(2*pi/Ns)*(i-1);%求第i槽的初始位
oi=(2*pi/Ns)*(i-1);
tk=k*pi/bsa;%k为正整数，相当于En

if n ~= tk
    q=1/2*(sin(n*(oi+bsa/2)+tk*bsa)/(n+tk)+sin(n*(oi+bsa/2)-tk*bsa)/(n-tk)-(sin(n*(oi-bsa/2))/(n+tk)+sin(n*(oi-bsa/2))/(n-tk)));
else
    q = (1/2) * bsa * cos(n*(oi - (1/2)*bsa));
end
end