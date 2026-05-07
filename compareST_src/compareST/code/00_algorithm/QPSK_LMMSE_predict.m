function[bits_err_bce, Le, LLR_e, SNR_out, exit_real, exit_estimate] = ...
    QPSK_LMMSE_predict(rx_data, ST_training, iter_num, frame_idx, interleave, msg, deltaNoise, h_L, algorithm_CE,subblock_len, xPayload_all, DataConvEncInted,code_gen,codeRate, punc,soft_sym,h_real,xi_h,xPayload_all_tx)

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
% soft_sym = zeros(block_symbol_len,tx_num);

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
    
    H_hat_list = LS(rx_data(1:size(Diction,1)),Diction,deltaNoise); % 可能加上拖尾效果更好*********
    % 考虑看看H_hat_list的分布
    
    % 用于验证信道估计的协方差
    xi_h_hat = sum(abs(H_hat_list - h_real).^2); % 实际信道估计的方差和 
    
    xi_b = 1; % 模都为1
    xi_c = mean(abs(ST_training).^2);
    xi_x_bar = 1- mean(abs(soft_sym).^2);
    N = size(Diction,1);
    xi_h_hat_estimate = (xi_h*h_L*xi_b*xi_x_bar+deltaNoise)/(xi_c+xi_b*(1-xi_x_bar))/N*h_L; % 重新推导一下公式,应该是这样的
    
    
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
        tmpMean = conv(reshape(tmp_.',size(tmp_,1)*size(tmp_,2),1),conj(f(end:-1:1)));
        rx_data_tmp = reshape(rx_data.',size(rx_data,1)*size(rx_data,2),1);
        tmpRx=conv(rx_data_tmp,conj(f(end:-1:1))); % 均衡式子3-49中接收数据部分
        x_hat_tmp=mu.*soft_sym + tmpRx(rx_num*(N1+(1:block_symbol_len)))+tmpMean(rx_num*(N1+(1:block_symbol_len)));
        x_hat((start_idx):(end_idx)) = x_hat_tmp((start_idx):(end_idx));
        
        %         x_hat = x_hat - ST_training; % 改成先扣除ST，然后均衡
        
%         % 方法2
%         mu=f'*s;
%         for idxCH = 1:rx_num
%             xn_Hn(:,idxCH)=-conv(H_hat(:,idxCH),x_bar);   % 均衡式子3-49中估计数据部分
%         end
%         znBar = reshape(xn_Hn.',size(xn_Hn,1)*size(xn_Hn,2),1);
%         rx_data_zero = [zeros(N2+1,1);rx_data;zeros(N1+1,1)];
%         znBar_zeros = [zeros(N2+1,1);znBar;zeros(N1+1,1)];
%         % 逐符号计算
%         for n = start_idx:end_idx
%             x_hat(n) = f'*((rx_data_zero(n+(1:(rx_num*(N1+N2+1))))) + znBar_zeros((n)+(1:(rx_num*(N1+N2+1)))) + x_bar(n) * s);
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
    
    SNR_out = mean(abs(conv(soft_sym,H_hat_list)).^2)/ mean(abs(rx_data-conv(soft_sym,H_hat_list)).^2);

    
    % 用于验证噪声功率
    xi_w =  sum(abs(rx_data-conv(xPayload_all_tx,H_hat_list)).^2); % 真实的噪声
    xi_c = mean(abs(ST_training).^2);
    xi_b = 1; % 模都为1
%     N = size(DictionAtom,1);
    N = block_symbol_len;    
%     xi_w_estimate = N*(deltaNoise+xi_b*xi_h_hat+xi_c*xi_h_hat);
    xi_w_estimate = N*(deltaNoise+xi_b*xi_h_hat_estimate+xi_c*xi_h_hat_estimate); % 预测的噪声
    
    % 蒙特卡洛求x_hat的均值和方差
    mu_real = (mean(x_hat./xPayload_all(:,frame_idx)));
    var_x_hat = mean(abs(x_hat - xPayload_all(:,frame_idx)).^2); % 这个误差和方差有什么区别？物理意义是不同的
    
    
    xi1 = (1+(1-vb)*fn'*s)^(-2)*(fn'*s-vb*fn'*s*s'*fn); % 根据2002mmse的式7下面
    xi2 = mu_real*(1-mu_real); % 根据2002mmse的式7下面
    tmp = xPayload_all(1,1);
    xi3 = var(x_hat(xPayload_all(:,frame_idx)==tmp,1)); % 真实的方差
    
    
    test_num = 100;
    tmp_mu_estimate_mon = zeros(test_num,1);
    
%     xi_h+xi_h_hat_estimate/h_L
%     mean(abs(H_hat_list).^2)
  
%     xi_h_hat_estimate = xi_h_hat;
    for test_idx = 1:test_num
        % 这里要根据xi_h_hat_estimate和xi_w_estimate生成"仿真信道",然后求均衡的均值

        h_tmp = (randn(120,1)+1j*randn(120,1))/sqrt(2)*sqrt(xi_h+xi_h_hat_estimate/h_L); % 这里要再推导一下
%         h_tmp = (randn(120,1)+1j*randn(120,1))/sqrt(2)*sqrt(xi_h+xi_h_hat_estimate*1/vb/6/h_L);
%         h_tmp = (randn(120,1)+1j*randn(120,1))/sqrt(2)*(sqrt(mean(abs(H_hat_list).^2)));
%         h_tmp = (randn(120,1)+1j*randn(120,1))/sqrt(2)*(xi_h);
%         h_tmp = H_hat_list; 
        
        row_tmp=[h_tmp(h_L:-1:1,:).' zeros(rx_num,N1+N2)];
        col_tmp=[h_tmp(h_L,:).';  zeros((N1+N2)*rx_num,1)];
        H_tmp=myToeplitz(col_tmp, row_tmp);  % 构造MIMO的toeplitz矩阵
        s_tmp=H_tmp*[zeros(1,N2+h_L-1) 1 zeros(1,N1)].';
        
        fn_tmp=(xi_w_estimate/N*eye(rx_num*(N1+N2+1))+vb*(H_tmp*H_tmp'))\s_tmp; %均衡器的抽头改写为ff
        f_tmp=(1+(1-vb)*fn_tmp'*s_tmp)\fn_tmp;       % 抽头系数
        
        tmp_mu_estimate_mon(test_idx,1) = f_tmp'*s_tmp;
        
%         % 尝试计算均衡符合来验证均值                
%         noise  = randn(size(rx_data,1),1)+1j*randn(size(rx_data,1),1)/sqrt(2)*sqrt(deltaNoise);
%         rx_data1 = conv(xPayload_all_tx(:,frame_idx), h_tmp) + noise;
%         for rx_idx = 1:rx_num
%             tmp2(:,rx_idx)=-conv(h_tmp(:,rx_idx),(x_bar));   % 均衡式子3-49中估计数据部分
%         end
%         tmpMean2 = conv(reshape(tmp2.',size(tmp2,1)*size(tmp2,2),1),conj(f_tmp(end:-1:1)));
%         rx_data2 = reshape(rx_data1.',size(rx_data1,1)*size(rx_data1,2),1);
%         tmpRx2=conv(rx_data2,conj(f_tmp(end:-1:1))); % 均衡式子3-49中接收数据部分
%         x_hat2=tmp_mu_estimate_mon(test_idx,1).*soft_sym + tmpRx2(rx_num*(N1+(1:block_symbol_len)))+tmpMean2(rx_num*(N1+(1:block_symbol_len)));
%         mu_real2 = (mean(x_hat2./xPayload_all(:,frame_idx)));

%         % 尝试计算均衡符合来验证均值 v2               
%         noise  = randn(size(rx_data,1),1)+1j*randn(size(rx_data,1),1)/sqrt(2)*sqrt(deltaNoise);
%         h = (randn(120,1)+1j*randn(120,1))/sqrt(2)*sqrt(xi_h);
%         rx_data1 = conv(xPayload_all_tx(:,frame_idx), h) + noise;
%         h_tmp = LS(rx_data1(1:size(Diction,1)),Diction,deltaNoise);
%         row_tmp=[h_tmp(h_L:-1:1,:).' zeros(rx_num,N1+N2)];
%         col_tmp=[h_tmp(h_L,:).';  zeros((N1+N2)*rx_num,1)];
%         H_tmp=myToeplitz(col_tmp, row_tmp);  % 构造MIMO的toeplitz矩阵
%         s_tmp=H_tmp*[zeros(1,N2+h_L-1) 1 zeros(1,N1)].';        
%         fn_tmp=(deltaNoise*eye(rx_num*(N1+N2+1))+vb*(H_tmp*H_tmp'))\s_tmp; %均衡器的抽头改写为ff
%         f_tmp=(1+(1-vb)*fn_tmp'*s_tmp)\fn_tmp;       % 抽头系数
%         
%         tmp_mu_estimate_mon(test_idx,1) = f_tmp'*s_tmp;
%         for rx_idx = 1:rx_num
%             tmp2(:,rx_idx)=-conv(h_tmp(:,rx_idx),(x_bar));   % 均衡式子3-49中估计数据部分
%         end
%         tmpMean2 = conv(reshape(tmp2.',size(tmp2,1)*size(tmp2,2),1),conj(f_tmp(end:-1:1)));
%         rx_data2 = reshape(rx_data1.',size(rx_data1,1)*size(rx_data1,2),1);
%         tmpRx2=conv(rx_data2,conj(f_tmp(end:-1:1))); % 均衡式子3-49中接收数据部分
%         x_hat2=tmp_mu_estimate_mon(test_idx,1).*soft_sym + tmpRx2(rx_num*(N1+(1:block_symbol_len)))+tmpMean2(rx_num*(N1+(1:block_symbol_len)));
%         mu_real2 = (mean(x_hat2./xPayload_all(:,frame_idx)));

        
    end 
    mu_estimate = mean(tmp_mu_estimate_mon); % 预测的均值(这个结果还是有点误差)
    xi_estimate = mu_estimate*(1-mu_estimate); % 预测的方差

    % 蒙特卡洛求外信息(根据估计的均值和方差)
    
    exit_real = ut_sample2mi(real(Le)'.*(1-2*DataConvEncInted(:,block_idx,tx_idx,frame_idx))); % 用于验证

%     mu_estimate = mu_real; % 只要mu_estimate估计得准确,外信息还挺准的
    
    signal_constellations = [1/sqrt(2)+1j*1/sqrt(2);-1/sqrt(2)+1j*1/sqrt(2);1/sqrt(2)-1j*1/sqrt(2);-1/sqrt(2)-1j*1/sqrt(2)];
    alpha_1 = signal_constellations(1); % 00
    alpha_2 = signal_constellations(2); % 10
    alpha_3 = signal_constellations(3); % 01
    alpha_4 = signal_constellations(4); % 11
    test_num = 10000;
    Lout_tmp = zeros(test_num*2,1);
    for test_idx = 1:test_num
        z_tmp = (randn(1,1)+1j*randn(1,1))/sqrt(2)*sqrt(xi_estimate)+alpha_1.*mu_estimate;% 随机生成均衡符号
        Lout_tmp(2*test_idx-1)= log((exp(-abs(z_tmp-alpha_1*mu_estimate).^2/xi_estimate)+exp(-abs(z_tmp-alpha_3*mu_estimate).^2/xi_estimate))/(exp(-abs(z_tmp-alpha_2*mu_estimate).^2/xi_estimate)+exp(-abs(z_tmp-alpha_4*mu_estimate).^2/xi_estimate)));
        Lout_tmp(2*test_idx)  = log((exp(-abs(z_tmp-alpha_1*mu_estimate).^2/xi_estimate)+exp(-abs(z_tmp-alpha_2*mu_estimate).^2/xi_estimate))/(exp(-abs(z_tmp-alpha_3*mu_estimate).^2/xi_estimate)+exp(-abs(z_tmp-alpha_4*mu_estimate).^2/xi_estimate)));
    end
    exit_estimate = ut_sample2mi(real(Lout_tmp)'.*(1-2*0)); % 预测的外信息

    
    %% 译码
    % 解交织
    prate = codeRate*length(code_gen);
    LLR_a = zeros(length(interleave)*prate,1);
    LLR_a_punc=(deint1000(Le,interleave))';
    LLR_a(punc)=LLR_a_punc;
    [bits_out, LLR_e]=conv_decoder(LLR_a,code_gen,1);     % 假设是归零的
    err_bit_cd = sum(abs(msg(:,block_idx,tx_idx,frame_idx)-bits_out));
    err_rate_cd = err_bit_cd/length(bits_out);
    
    bits_err_bce(iter_idx+1) = err_bit_cd;
    
    % 交织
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
    fprintf('bce算法:     %d            %f \n',  err_bit_cd, err_rate_cd);
    
    %     % 保存数据并输出结果
    %     if ret_cd == 1    % CRC16校验成功可提前跳出
    %         break;
    %     elseif ret_cd == 0 && iter_idx==iter_num
    %         fprintf('bce算法解码失败 \n');
    %     end
    
    
    
end
end

% my_exit_plot(exit_e, exit_a, iter_num);












