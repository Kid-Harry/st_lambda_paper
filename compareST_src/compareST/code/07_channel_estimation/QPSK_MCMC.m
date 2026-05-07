% SBL-EM算法
function [h, Xi, var] = QPSK_MCMC(y, Q, var)
    
    % EM迭代    
    iter_num = 4;
    Rm = eye(size(Q,2))*10^(0); % 信道协方差矩阵,初始化为单位矩阵(原来是10^(-3),这里影响这么大吗？)
    L = size(Q,2);
    data_len = size(Q,1);
    yita = ones(L,1)*10^(-3);
    h = zeros(L,1);
    
    delta = 10^(-3); % 迭代结束阈值
    
    for iter_idx = 1:iter_num
        h_last = h; % 上一次迭代的结果
        
        % E步,求h的概率分布
        covar = inv(Q'*Q+var*inv(Rm)); % 估计的协方差矩阵(这个输出以后再block_CE中会再乘上噪声方差)
        Xi = covar*var; % 式(10)
        
        % 原文操作
        h = covar*Q'*y; % 式(11)  
        
        % MCMC采样
        
        xita = h; 
        for sampling_idx = 1:1
            for l = 1:L
                Q_ = Q; Q_(:,l) = [];
                if sampling_idx==1
                    xita_ = xita; 
                    xita_(l) = [];
                else
                    xita_ = xita(:,sampling_idx-1); xita_(l) = [];
                end
                y_ = y - Q_*xita_;
                yita_(l) = 1/var*Q(:,l)'*Q(:,l) + yita(l);
                mu(l,1) = 1/yita_(l)/var*Q(:,l)'* y_;
                xita(l,sampling_idx) = h(l,1);
            end
        end
        
%         xita_mean = mean(xita(:,21:40),2);
        h = mu;
        
        % M步,求噪声方差估计,信道协方差矩阵
        for l = 1:L
            
            yita(l) = Xi(l,l)+h(l)'*h(l);
            Rm(l,l) = yita(l);            
            
        end
        Res = abs(y - Q*h);
        var = (sum(Res.^2)+var*(L - trace(Xi*Rm^(-1))))/data_len; 
        
        if sum(abs(h-h_last))/sum(abs(h))<delta 
            break; % 小于阈值提前跳出
        end
        
    end
%     figure;plot(yita);
    
end
