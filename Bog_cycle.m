function [q]=Bog_cycle(A1,C1,o,NN,ic,a,qeta,j,deta,ct,k_factor)
%求解径向磁密，调用此函数
p=4;
if ct==1
    c = 1;
else
    c = p;
end
Rs=0.06;
Rr=0.052;
r = 0.05885;%r决定了在哪一个圆周的径向磁密，一般选气隙中心线位置处半径。
sum=0;

for n=1:ct/c:NN
    if ic == 0
        s1=-A1(n)*Rs/r*En(r,Rr,n*ct*k_factor)/En(Rs,Rr,n*ct*k_factor)*cos(n*ct*k_factor*o);
        s2=-C1(n)*Rs/r*En(r,Rr,n*ct*k_factor)/En(Rs,Rr,n*ct*k_factor)*sin(n*ct*k_factor*o);
        w=s1+s2;
        sum=sum+w;
    else
        s1=-(A1(n)*Rs/r*En(r,Rr,n*ct*k_factor)/En(Rs,Rr,n*ct*k_factor)-Xn1_cycle(r,n,ic,a,j,ct*k_factor,k_factor)*sin(n*ct*k_factor*qeta)*sin(n*ct*k_factor*deta))*cos(n*ct*k_factor*o);
        s2=-(C1(n)*Rs/r*En(r,Rr,n*ct*k_factor)/En(Rs,Rr,n*ct*k_factor)+Xn1_cycle(r,n,ic,a,j,ct*k_factor,k_factor)*sin(n*ct*k_factor*qeta)*cos(n*ct*k_factor*deta))*sin(n*ct*k_factor*o);
        w=s1+s2;
        sum=sum+w;
    end

end

q=sum;
end