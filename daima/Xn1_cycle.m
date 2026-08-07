function [q]=Xn1_cycle(r,m,ic,a,j,ct,k_factor)
Rs=0.06;
Rr=0.052;
p=4;
u0=4*pi*10^(-7);
n=m*ct;
q=Rs/r*En(r,Rr,n)/En(Rs,Rr,n)*(u0*(-1)^(j-1)*ic/pi*Pn(Rr,a,n)*(Rr/Rs)^n*Rs^-1)-(u0*(-1)^(j-1)*ic/pi*Pn(Rr,a,n)*(Rr/r)^n*r^-1);

end