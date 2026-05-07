function [H_hat_list, covar_cf] = BCE_MP(H_hat_list_all,covar_list_all, alpha)

% 输入:
% H_hat_list_all是估计的信道矩阵,大小为:信道长度*分块数*接收通道数
% covar_list_all是一个cell,是H_hat_list_all信道估计的协方差矩阵
% alpha是估计的相关系数

h_L = size(H_hat_list_all,1);
subblock_num = size(H_hat_list_all,2)-2;
ch_num = size(H_hat_list_all,3);

H_hat_list_aF = zeros(h_L,subblock_num,ch_num);
H_hat_list_bF = zeros(h_L,subblock_num,ch_num);
h_b =           zeros(h_L,subblock_num,ch_num);
covar_aF = cell(subblock_num,ch_num);
covar_bF = cell(subblock_num,ch_num);
covar_b = cell(subblock_num,ch_num);
covar_cf = cell(subblock_num,ch_num);

% alpha = 0.9;
% beta = 0.00002; 

for ch_idx = 1:ch_num
    
    % 前向传递
    for subblock_idx = 1:subblock_num     
        % 上一块的信道
        if subblock_idx == 1
            haF = H_hat_list_all(:,1,ch_idx);
            VaF = covar_list_all{1,ch_idx};
        else
            haF = H_hat_list_aF(:,subblock_idx-1,ch_idx); 
            VaF = covar_aF{subblock_idx-1,ch_idx};
        end        
%         % alpha估计
%         H1 = H_hat_list_all(:,subblock_idx,ch_idx);
%         H2 = H_hat_list_all(:,subblock_idx+1,ch_idx);
%         alpha = (H1'*H2/sqrt(H1'*H1)/sqrt(H2'*H2));
        % 式8
        h_a = alpha*haF; 
        % beta估计
        beta = sum(abs(H_hat_list_all(:,subblock_idx+1,ch_idx)-h_a).^2)/h_L; % 信道估计的方差怎么估计？
        % 式9
        covar_a = alpha^2*VaF+beta*eye(h_L,h_L); 
        % 式5
        covar_aF{subblock_idx,ch_idx} = inv(inv(covar_list_all{subblock_idx+1,ch_idx})+inv(covar_a)); 
        % 式6
        H_hat_list_aF(:,subblock_idx,ch_idx) = covar_aF{subblock_idx,ch_idx}*(inv(covar_list_all{subblock_idx+1,ch_idx})*H_hat_list_all(:,subblock_idx+1,ch_idx) + inv(covar_a)*h_a);

    end

    % 反向传递 
    for subblock_idx = subblock_num:-1:1
        if subblock_idx==subblock_num
            hbFp1 = H_hat_list_all(:,end,ch_idx);
            VhbFp1 = covar_list_all{end,ch_idx};
        else
            hbFp1 = H_hat_list_bF(:,subblock_idx+1,ch_idx); % 上一块的信道
            VhbFp1 = covar_bF{subblock_idx+1,ch_idx};
        end
%         % alpha估计
%         H1 = H_hat_list_all(:,subblock_idx,ch_idx);
%         H2 = H_hat_list_all(:,subblock_idx+1,ch_idx);
%         alpha = (H1'*H2/sqrt(H1'*H1)/sqrt(H2'*H2));
        % 式14
        h_b(:,subblock_idx,ch_idx) = alpha^(-1)*hbFp1;
        % beta估计
        beta = sum(abs(H_hat_list_all(:,subblock_idx+1,ch_idx)-h_b(:,subblock_idx,ch_idx)).^2)/h_L; % 信道估计的方差怎么估计？
        % 式15
        covar_b{subblock_idx,ch_idx} = alpha^(-2)*(VhbFp1+beta*eye(h_L,h_L)); 
        % 式12
        covar_bF{subblock_idx,ch_idx} = inv(inv(covar_list_all{subblock_idx+1,ch_idx})+inv(covar_b{subblock_idx,ch_idx})); 
        % 式13
        H_hat_list_bF(:,subblock_idx,ch_idx) = covar_bF{subblock_idx,ch_idx}*(inv(covar_list_all{subblock_idx+1,ch_idx})*H_hat_list_all(:,subblock_idx+1,ch_idx) + inv(covar_b{subblock_idx,ch_idx})*h_b(:,subblock_idx,ch_idx));
    end

    % 合并
    for subblock_idx = 1:subblock_num
        % 式18
        covar_cf{subblock_idx,ch_idx} = inv(inv(covar_aF{subblock_idx,ch_idx}) + inv(covar_b{subblock_idx,ch_idx}));                    
        % 式19
        H_hat_list(:,subblock_idx,ch_idx) = covar_cf{subblock_idx,ch_idx}*(inv(covar_aF{subblock_idx,ch_idx})*H_hat_list_aF(:,subblock_idx,ch_idx)+inv(covar_b{subblock_idx,ch_idx})*h_b(:,subblock_idx,ch_idx));
    end

end

