% 匹配追踪算法
function [h,covar] = MMSE(y, Q, var)

    tmp = inv(Q'*Q+var*eye(size(Q,2))); % 估计的协方差矩阵(这个输出以后再block_CE中会再乘上噪声方差)
    h = tmp*Q'*y; 
    covar = var*tmp;
    
end
