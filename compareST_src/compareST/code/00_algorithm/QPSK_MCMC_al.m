function[bits_err_bce, SNR_dB] = ...
    QPSK_MCMC_al(rx_data, ST_training, iter_num, frame_idx, interleave, msg, deltaNoise, h_L, algorithm_CE,subblock_len, xPayload_all, DataConvEncInted,code_gen,codeRate,punc)

bits_err_bce = zeros(iter_num+1,1);     % 误码率向量
block_symbol_len = size(ST_training,1); % 一个块包含多少个基带发送符号

% MMSE多通道算法(SIMO)
tx_num = size(ST_training,2);
rx_num = size(rx_data,2); % 接收端通道数
% h_L = 22;  % 假设信道长度
% Nmsts =72;        % bmp最大估计数

% 滤波器阶数
N1 = h_L;
N2 = 20;

% deltaNoise = 0.1; % 噪声功率,需要在提取基带信号前计算*****************

% algorithm_CE = 'EM'; % 信道估计算法

% 软符号初始化
soft_sym = zeros(block_symbol_len,tx_num);

% LLR_e = zeros(block_symbol_len*2,1); % 第0次迭代初始化为0(用在论文里的频域均衡III-C)

tx_idx = 1;
block_idx = 1;
for iter_idx = 0:iter_num
    fprintf('第%d次迭代:  ',iter_idx);
    
    %% 信道估计
    x_bar = ST_training + soft_sym;
    vn = 1-(abs(soft_sym)).^2;  % 方差更新
    
    DictionAtom = [x_bar;zeros(h_L-1,1)];
    Diction = toeplitz(DictionAtom,[DictionAtom(1),zeros(1,h_L-1)]);
    
    % 分块信道估计
    %     subblock_len = 1024; % 一个子块的长度
    subblock_num = block_symbol_len/subblock_len;
    range_CE = zeros(subblock_num,2);
    for subblock_idx = 1:subblock_num
        range_CE(subblock_idx,1) = 1+(subblock_idx-1)*subblock_len;
        range_CE(subblock_idx,2) = subblock_idx*subblock_len;
    end
%     [H_hat_list, covar_list] = block_CE(rx_data,Diction,h_L,range_CE,algorithm_CE, deltaNoise); % 输出为H_hat_list,大小h_L*subblock_num*ch_num
    
%     H_hat_list = LS(rx_data(1:size(Diction,1)),Diction,deltaNoise); % 可能加上拖尾效果更好*********
%     H_hat_list = QPSK_EM(rx_data(1:size(Diction,1)),Diction,deltaNoise); 
    H_hat_list = QPSK_MCMC(rx_data(1:size(Diction,1)),Diction,deltaNoise); 
    
    %     a = diag(covar_list{1});
    %     H_hat_list = mean(H_hat_list,2);
    %     H_hat_list = [H_hat_list,H_hat_list,H_hat_list,H_hat_list];
    
%         H_hat_list = h_real; % 真实信道
    %     plot(abs(H_hat_list));
    %     % BCE信道估计
%     alpha = 1;
%     if subblock_len~=block_symbol_len
%         [H_hat_list] = BCE_MPyang(H_hat_list, covar_list, alpha);  % 按照论文里的实现,效果与BCE_MP一样 % 只有当beta固定为0.00002时，效果才比较好
%         %         [H_hat_list2] = BCE_MP(H_hat_list, covar_list, alpha);
%         %         H_hat_list = mean(H_hat_list,2);
%         %         H_hat_list = [H_hat_list,H_hat_list,H_hat_list,H_hat_list];
%         
%     end
    
    %     figure(2);plot(abs(H_hat_list));
    
    
    %% 均衡
    
    % LMMSE分块均衡
    x_hat = zeros(block_symbol_len,1);   % 均衡符号初始化
    subblock_num = size(range_CE,1);
    Le=zeros(1,block_symbol_len*2);
    for subblock_idx = 1:subblock_num
        start_idx = range_CE(subblock_idx,1); % 分块开始下标
        end_idx = range_CE(subblock_idx,2);     % 分块结束下标
        
        H_hat = H_hat_list(:,subblock_idx,:);
        
        % 信道矩阵
        row=[H_hat(h_L:-1:1,:).' zeros(rx_num,N1+N2)];
        col=[H_hat(h_L,:).';  zeros((N1+N2)*rx_num,1)];
        H=myToeplitz(col, row);  % 构造MIMO的toeplitz矩阵
        s=H*[zeros(1,N2+h_L-1) 1 zeros(1,N1)].';
        
        % 均衡器系数
        vb=mean(vn(start_idx:end_idx)); %对方差vn取平均
        fn=(deltaNoise*eye(rx_num*(N1+N2+1))+vb*(H*H'))\s; %均衡器的抽头改写为ff
        f=(1+(1-vb)*fn'*s)\fn;       % 抽头系数
        
        % 方法1
        mu=f'*s;
        for rx_idx = 1:rx_num
            tmp_(:,rx_idx)=-conv(H_hat(:,rx_idx),(x_bar));   % 均衡式子3-49中估计数据部分
        end
        
%         residual = rx_data + tmp_;
%         x_axis = -4:0.02:4;
%         tmp1_exp = residual(:);
%         tmp1_exp = tmp1_exp/sqrt(var(tmp1_exp))*1.2;
%         [n_mean,xout]=hist(imag(tmp1_exp),x_axis);
%         figure();semilogy(xout,n_mean/(max(n_mean)),'linewidth',1.7);hold on;

        
        tmpMean = conv(reshape(tmp_.',size(tmp_,1)*size(tmp_,2),1),conj(f(end:-1:1)));
        rx_data_tmp = reshape(rx_data.',size(rx_data,1)*size(rx_data,2),1);
        tmpRx=conv(rx_data_tmp,conj(f(end:-1:1))); % 均衡式子3-49中接收数据部分
        x_hat_tmp=mu.*soft_sym + tmpRx(rx_num*(N1+(1:block_symbol_len)))+tmpMean(rx_num*(N1+(1:block_symbol_len)));
        x_hat((start_idx):(end_idx)) = x_hat_tmp((start_idx):(end_idx));
        
        %         x_hat = x_hat - ST_training; % 改成先扣除ST，然后均衡
        
        %         % 方法2
        %         for idxCH = 1:ch_num
        %             xn_Hn(:,idxCH)=-conv(H_hat(:,idxCH),xn);   % 均衡式子3-49中估计数据部分
        %         end
        %         znBar = reshape(xn_Hn.',size(xn_Hn,1)*size(xn_Hn,2),1);
        %         % 逐符号计算
        %         for n = (start_idx-Nt):(end_idx-Nt)
        %             x_hat(n) = f'*((rx_data(-N2+n-1)+(1:(ch_num*(N1+N2+1)))) + znBar((-N2+n-1)+(1:(ch_num*(N1+N2+1)))) + xn(Nt+(block_idx-1)*Ns+n) * s);
        %         end
        
        
        % 解映射，mmse方法
        p=H'*f;        %中间变量
        pp=abs(p).^2;
        tmp1=conv(vn,pp(end:-1:1));
        K=deltaNoise*(f'*f);   %n0*Kf
        Q = K+tmp1(N1+(1:block_symbol_len))-vn.*abs(mu)^2;
        
        Le((2*start_idx-1):2:2*end_idx)=real(sqrt(8)*mu*real(x_hat(start_idx:end_idx))./Q(start_idx:end_idx)); % 要传实数给turbo,否则会出现NaN,具体原因待察
        Le((2*start_idx):2:2*end_idx)=real(sqrt(8)*mu*imag(x_hat(start_idx:end_idx))./Q(start_idx:end_idx));
        
    end
    
    exit_a(iter_idx+1) = ut_sample2mi(real(Le)'.*(1-2*DataConvEncInted(:,block_idx,tx_idx,frame_idx)));
    
    %% 译码
    % 解交织
%     LLR_a=(deint1000(Le,interleave))';
%     LLR_a=LLR_a*0.3;
%     LLR_a = 0.9*LLR_a.*exp(-0.001*abs(LLR_a));

    prate = codeRate*length(code_gen);
    LLR_a = zeros(length(interleave)*prate,1);
    LLR_a_punc=(deint1000(Le,interleave))';
    LLR_a(punc)=LLR_a_punc;
    
    [bits_out, LLR_e]=conv_decoder(LLR_a,code_gen,1);     % 假设是归零的
    err_bit_cd = sum(abs(msg(:,block_idx,tx_idx,frame_idx)-bits_out));
    err_rate_cd = err_bit_cd/length(bits_out);
    
    bits_err_bce(iter_idx+1) = err_bit_cd;
    
    % 交织
    LLR_e = LLR_e(punc); % 这里应该要截短
    LLR_e = int1000(LLR_e,interleave);          % 外信息计算软估计符号
    
    % 映射
    llr_xn(:,1)=LLR_e(1:2:end);
    llr_xn(:,2)=LLR_e(2:2:end);
    for n=1:block_symbol_len
        soft_sym_tmp = 1/sqrt(2)*(tanh(llr_xn(n,1)/2)+tanh(llr_xn(n,2)/2)*1i); % 与式(27)一致
        soft_sym(n,block_idx,tx_idx)=soft_sym_tmp;
    end
    
    exit_e(iter_idx+1) = ut_sample2mi(real(LLR_e).*(1-2*DataConvEncInted(:,block_idx,tx_idx,frame_idx)));
    % 解码校验
    fprintf('ST算法:     %d            %f \n',  err_bit_cd, err_rate_cd);
    
    % SNR估计
    S = mean(abs(H_hat_list).^2)*h_L;
    N = mean(abs(rx_data-conv(H_hat_list,(xPayload_all(:,frame_idx)))).^2);
    SNR_dB(iter_idx+1,1) = 10*log10(S/N);
    
end

% my_exit_plot(exit_e, exit_a, iter_num);

end











