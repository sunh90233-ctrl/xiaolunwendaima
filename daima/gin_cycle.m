function [q] = gin_cycle(n,i)

    
    bsa=4.8/60;
    Ns=48;
    oi=(2*pi/Ns)*(i-1);
    q=-(1/n)*(cos(n*(oi+bsa/2))-cos(n*(oi-bsa/2)));
end