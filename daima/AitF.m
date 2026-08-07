function [q]=AitF(An2i,B02i,i,n)%i对应槽数，对一相中的8个槽进行计算
Ns=48;
bsa=4.8/60;
Rsb=0.105;%定子外径（半径）
Rs=0.06;%定子内径（半径）
S=(bsa/2)*(Rsb^2-Rs^2);%扇形面积求解，再做差

oi=(2*pi/Ns)*(i-1);%以第一个槽的中心线为坐标原点，oi为磁极中心线与第i个槽中心线的夹角
o1=(2*pi/Ns)*(i-1)-bsa/2;%下限Rsb
o2=(2*pi/Ns)*(i-1)+bsa/2;%上限Rs

a=zeros(1,n);
for e=(i-1)*n+1:i*n
    a(e-(i-1)*n)=An2i(e);%取出An2i中对应的槽的谐波系数
end

sum=0;
for k=1:n
      %求双重积分的过程，因为是Az2i(r,o)是变量分离的函数，所以可以对这两个变量分别求积分再相乘
    En=k*pi/bsa;
    f1=intPn(Rsb,Rsb,En);%上限值
    f2=intPn(Rs,Rsb,En);%下限值
    f3=sin(En*(o2+bsa/2-oi))/En;%上限值，对郭思源大论文的公式（3.42）不考虑电流密度的情况下对“o”求原函数，下同。
    f4=sin(En*(o1+bsa/2-oi))/En;%下限值

    w=a(k)*(f1-f2)*(f3-f4)/Pn(Rs,Rsb,En);%上下限相减，再乘以系数An2i、PEn(Rs,Rsb)，见郭思源大论文的公式（3.42）
    sum=sum+w;%对对应的n次谐波的数值进行求和
end

q=sum+B02i(i)*S;  %见郭思源大论文的公式（3.42），有常数项，对常数项积分就相当于乘以槽的面积
end

