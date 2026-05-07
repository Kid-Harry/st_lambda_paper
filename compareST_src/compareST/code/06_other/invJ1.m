function sigma = invJ1(I)
%     sigma = (-1.0/0.3037*log2(1.0-I.^(1.0/1.1064))).^(1.0/(2.0*0.8935));
    Istar = 0.3646;
    a1 = 1.09542;  b1 = 0.214217; c1 = 2.33727; 
    a2 =0.706692; b2 = 0.386013; c2 =-1.75017;
    
    if I>=0 && I<=Istar
        sigma = a1*I^2+b1*I+c1*sqrt(I);
    else
        sigma = -a2*log(b2*(1-I))-c2*I;
    end
end