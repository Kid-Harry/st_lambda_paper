function [H_CE, covar] = CE_choose(y_data, Diction, algorithm_CE, h0, sigma)

h_L = 120; % 信道长度
Nmsts =72; % 实际抽头
% (稀疏度参考文献2016 Iterative Channel Estimation and Turbo Equalization 
% for Multiple-Input Multiple-Output Underwater Acoustic
% Communications)式12的稀疏度计算

% h_L = 192; % 信道长度
% Nmsts =144; % 实际抽头

if strcmp(algorithm_CE,'MP')
    
    % H_CE = bmp(y_data,Diction,Nmsts);
    H_CE = QPSK_MP(y_data,Diction,Nmsts);
    covar = [];
    
elseif strcmp(algorithm_CE,'OMP')
    
    H_CE = QPSK_OMP(y_data,Diction,Nmsts);
    covar = [];
    
elseif strcmp(algorithm_CE,'NLMS')
    
    stepNLMS = 0.6;
    [~, ~, ~, HtmpNLMS]  =   NLMS(y_data.',Diction(:,1).',h_L,stepNLMS);
    H_CE = HtmpNLMS.';
    covar = [];
    
elseif strcmp(algorithm_CE,'IPNLMS')
    
    stepIPNLMS = 0.6;
    [~, ~, ~, HtmpIPNLMS]  =   IPNLMS(y_data.',Diction(:,1).',h_L,stepIPNLMS, h0);
    H_CE = HtmpIPNLMS.';   
    covar = [];
    
elseif strcmp(algorithm_CE,'PNLMS')
    
    stepPNLMS = 0.6;
    [~, ~, ~, HtmpIPNLMS]  =   PNLMS(y_data.',Diction(:,1).',h_L,stepPNLMS);
    H_CE = HtmpIPNLMS.';   
    covar = [];
    
 
elseif strcmp(algorithm_CE,'LMS')

    [~, ~, ~, HtmpIPNLMS]  =   LMS(y_data.',Diction(:,1).',h_L);
    H_CE = HtmpIPNLMS.';   
    covar = [];
    
elseif strcmp(algorithm_CE,'LS')
    
    [H_LS,covar] = LS(y_data,Diction,sigma);
    H_CE = H_LS;
    
elseif strcmp(algorithm_CE,'LCE_MP')
    
    [H_LS,covar] = LCE_MP(y_data,Diction,sigma);
    H_CE = H_LS;
    
elseif strcmp(algorithm_CE,'ALS')
    
    [H_CE,covar] = QPSK_ALS(y_data,Diction);
    
    
elseif strcmp(algorithm_CE,'MMSE')
    
    [H_CE,covar] = MMSE(y_data,Diction,sigma);
    
elseif strcmp(algorithm_CE,'EM')
    
    [H_CE,covar,var] = QPSK_EM(y_data,Diction,sigma);  
    covar = covar*var; % 乘以方差,得到协方差矩阵
    

    

end



