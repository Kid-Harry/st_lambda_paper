% SBL-EM算法
function [h, Xi, var] = QPSK_EM(y, Q, var)
    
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

        
        % Xi = inv(1/var*Q'*Q+inv(Rm)); % 估计的协方差矩阵
        Xi = covar*var; % 式(10)
        
        % 原文操作
        h = covar*Q'*y; % 式(11)  
        
%         % 修改操作
%         if iter_idx>1
%             h = covar*(Q'*y+var*inv(Rm)*h);   
%             % h = covar*(Q'*y);   
%         else
%             h = covar*(Q'*y);   
%         end

        
        % M步,求噪声方差估计,信道协方差矩阵
        for l = 1:L
            
            % X. Qin, F. Qu and Y. R. Zheng, "Bayesian Iterative Channel Estimation and Turbo Equalization 
            % for Multiple-Input–Multiple-Output Underwater Acoustic Communications," in IEEE Journal of Oceanic 
            % Engineering, vol. 46, no. 1, pp. 326-337, Jan. 2021, doi: 10.1109/JOE.2019.2956299.
            yita(l) = Xi(l,l)+h(l)'*h(l);
            
%             % Tipping, Michael. (2001). Sparse Bayesian Learning and the Relevance Vector Machine. Journal 
%             % of Machine Learning Research. 1. 211-244. 
%             yita_(l,1) = 1/((1-yita(l)*Xi(l,l))/(h(l)'*h(l))); 
            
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
