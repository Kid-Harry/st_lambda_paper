% Generate Gaussian distributed a priori LLRs
% Copyright (C) 2008  Robert G. Maunder
% I=J2(sigma) and sigma=invJ2(I) come from reference[6]

% 根据互信息,产生对符号的先验信息
function llrs = generate_llrs(bits, mutual_information)
% bits 发送原始比特
% mutual_information 希望得到的互信息(随机生成似然比后再计算的互信息,可能与要求的不同)
    if(mutual_information < 0 || mutual_information >= 1)
        error('mutual_information must be in the range [0,1)');
    end
	sigma = invJ1(mutual_information);
	llrs = randn(1,length(bits))*sigma - (bits-0.5)*sigma^2;    % BPSK: 1-2x
end

% function test
%     sigma_A = [0:0.01:7];
%     I_A1 = J1(sigma_A);
%     I_A2 = J2(sigma_A);
%     figure;plot(sigma_A,I_A1,'b',sigma_A,I_A2,'r');
%     
%     I_A = [0.001:0.01:1];
%     sigma_A1 = invJ1(I_A);
%     sigma_A2 = invJ2(I_A);
%     figure;plot(I_A,sigma_A1,'b',I_A,sigma_A2,'r');
% end

function I = J1(sigma)
    I = (1.0-2.0.^(-0.3037*sigma.^(2*0.8935))).^1.1064;
end

% 根据互信息,求信息的方差(这里不是指信道白噪声方差,而是外信息方差)
function sigma = invJ1(I)
    sigma = (-1.0/0.3037*log2(1.0-I.^(1.0/1.1064))).^(1.0/(2.0*0.8935));
end

function I = J2(sigma)
    sigma_threshold = 1.6363;
    sigma = reshape(sigma,length(sigma),1);
    s = [sigma.^3 sigma.^2 sigma ones(size(sigma))];
    a = [-0.0421061 0.209252 -0.00640081 0];
    b = [0.00181491 -0.142675 -0.0822054 0.0549608];
    I = s*a'.*(sigma>=0 & sigma<=sigma_threshold)...
        +(1-exp(s*b')).*(sigma>sigma_threshold & sigma<=10)...
        +1.0*(sigma>10);
end

function sigma = invJ2(I)
    I_threshold = 0.3646;
    I = reshape(I,length(I),1);
    s = [I.^2 I sqrt(I)];
    a = [1.09542 0.214217 2.33727];
    b = [0.706692 0.386013 -1.75017];
    sigma = s*a'.*(I>=0 & I<=I_threshold)...
        +(-b(1)*log(b(2)*(1-I))-b(3)*I).*(I>I_threshold & I<1)...
        +10.0*(I==1);    
end