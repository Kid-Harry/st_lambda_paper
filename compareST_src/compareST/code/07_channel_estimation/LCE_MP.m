% 匹配追踪算法
function [h,covar] = LCE_MP(y, Q, var)
    

    tmp = inv(Q'*Q); % 估计的协方差矩阵
    
    %     h = inv(Q'*Q)*Q'*y;
    h = tmp*Q'*y;   

    covar = var * tmp;
    
end
