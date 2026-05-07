function[bits_err_bce] = ...
    QPSK_yang(rx_data, ST_training, iter_num, frame_idx, interleave, msg, deltaNoise, h_real, xPayload_all)

bits_err_bce = zeros(iter_num+1,1);     % 误码率向量
block_symbol_len = size(ST_training,1); % 一个块包含多少个基带发送符号

% MMSE多通道算法(SIMO)
tx_num = size(ST_training,2);
rx_num = size(rx_data,2); % 接收端通道数
h_L = 22;  % 假设信道长度
% Nmsts =72;        % bmp最大估计数

% 滤波器阶数
N1 = 22;
N2 = 22;

% deltaNoise = 0.1; % 噪声功率,需要在提取基带信号前计算*****************

algorithm_CE = 'LS'; % 信道估计算法

% 软符号初始化
soft_sym = zeros(block_symbol_len,tx_num);

LLR_e = zeros(block_symbol_len*2,1); % 第0次迭代初始化为0(用在论文里的频域均衡III-C)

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
    range_CE = [1 1024];
    [H_hat_list, covar_list] = block_CE(rx_data,Diction,h_L,range_CE,algorithm_CE, deltaNoise); % 输出为H_hat_list,大小h_L*subblock_num*ch_num
    
    %     [H_hat_list, covar_list] = QPSK_LS(rx_data, Diction);
    
    H_hat_list = h_real; % 真实信道
    %     % BCE信道估计
    %     alpha = 0.8;
    %     [H_hat_list] = BCE_MP(H_hat_list, covar_list, alpha);
    
    %% 均衡
    
    %     % LMMSE分块均衡
    %     x_hat = zeros(block_symbol_len,1);   % 均衡符号初始化
    %     %             subblock_num = 4;
    %     subblock_num = size(range_CE,1);
    %     for subblock_idx = 1:subblock_num
    %         start_idx = range_CE(subblock_idx,1); % 分块开始下标
    %         end_idx = range_CE(subblock_idx,2);     % 分块结束下标
    %
    %         H_hat = H_hat_list(:,subblock_idx,:);
    %
    %         % 信道矩阵
    %         row=[H_hat(h_L:-1:1,:).' zeros(rx_num,N1+N2)];
    %         col=[H_hat(h_L,:).';  zeros((N1+N2)*rx_num,1)];
    %         H=myToeplitz(col, row);  % 构造MIMO的toeplitz矩阵
    %         s=H*[zeros(1,N2+h_L-1) 1 zeros(1,N1)].';
    %
    %         % 均衡器系数
    %         vb=mean(vn); %对方差vn取平均
    %         fn=(deltaNoise*eye(rx_num*(N1+N2+1))+vb*(H*H'))\s; %均衡器的抽头改写为ff
    %         f=(1+(1-vb)*fn'*s)\fn;       % 抽头系数
    %
    %         %         for rx_idx = 1:rx_num
    %         %             xn_Hn(:,rx_idx)=-conv(H_hat(:,rx_idx),x_bar);   % 均衡式子3-49中估计数据部分
    %         %         end
    %         %         znBar = reshape(xn_Hn.',size(xn_Hn,1)*size(xn_Hn,2),1);
    %         %         % 逐符号计算
    %         %         for n = (start_idx):(end_idx)
    %         %             x_hat(n,1) = f'*(rx_data(rx_num*(-N2+n-1)+(1:(rx_num*(N1+N2+1)))) + znBar(rx_num*(-N2+n-1)+(1:(rx_num*(N1+N2+1)))) + xn(n) * s);
    %         %         end
    %
    %         mu=f'*s;
    %         for rx_idx = 1:rx_num
    %             tmp_(:,rx_idx)=-conv(H_hat(:,rx_idx),x_bar);   % 均衡式子3-49中估计数据部分
    %         end
    %         tmpMean = conv(reshape(tmp_.',size(tmp_,1)*size(tmp_,2),1),conj(f(end:-1:1)));
    %         rx_data_tmp = reshape(rx_data.',size(rx_data,1)*size(rx_data,2),1);
    %         tmpRx=conv(rx_data_tmp,conj(f(end:-1:1))); % 均衡式子3-49中接收数据部分
    %         x_hat_tmp=mu.*x_bar + tmpRx(rx_num*(N1+(1:block_symbol_len)))+tmpMean(rx_num*(N1+(1:block_symbol_len)));
    %         x_hat((start_idx):(end_idx)) = x_hat_tmp((start_idx):(end_idx));
    %
    %         x_hat = x_hat - ST_training;
    %     end
    %     p=H'*f;        %中间变量
    %
    %     % 解映射，mmse方法
    %     pp=abs(p).^2;
    %     tmp1=conv(vn,pp(end:-1:1));
    %     K=deltaNoise*(f'*f);   %n0*Kf
    %     Q = K+tmp1(N1+(1:block_symbol_len))-vn.*abs(mu)^2;
    %     Le=zeros(1,block_symbol_len*2);
    %     Le(1:2:2*block_symbol_len)=real(sqrt(8)*mu*real(x_hat(1:block_symbol_len))./Q); % 要传实数给turbo,否则会出现NaN,具体原因待察
    %     Le(2:2:2*block_symbol_len)=real(sqrt(8)*mu*imag(x_hat(1:block_symbol_len))./Q);
    
    %% 2021JOE_yang中的算法
    % 频域
    Ns = 1024; % 一个子块的长度
    subblock_num = size(range_CE,1);
    for subblock_idx = 1:subblock_num
        D(:,subblock_idx) = sqrt(Ns)*(1/sqrt(Ns))*fft(H_hat_list(:,subblock_idx),Ns); % 式25
        %         D(:,subblock_idx) = sqrt(Ns)*(1/sqrt(Ns))*dftmtx(Ns)*[H_hat_list(:,subblock_idx);zeros(Ns-h_L,1)];
    end
    
    m_a = soft_sym; % 式27
%     m_a = zeros(block_symbol_len,tx_num);
    v_a = vn; % 式28
%     v_a = ones(block_symbol_len,tx_num); 
    v_bar = mean(v_a); % 式29上面的说明
    
    
    % 式26(需要改成分段)为什么算出来是负的？应该主要是信道估计的问题
%     delta_i = (mean(abs(rx_data).^2)-sum(abs(H_hat_list).^2)); % 如果第0次迭代就无法解调，主要是因为这里为负
    delta_i = deltaNoise;
%     % 2021yang论文中的操作
%     tmp_sum = 0;
%     for idx = 1:Ns
%         tmp_sum = tmp_sum + 1/(1/v_bar+abs(D(idx,subblock_idx))^2/delta_i); %
%     end
%     v_p  = ones(Ns,1)*1/Ns*tmp_sum; % 式29
    
    % 2011论文的操作,式2b
%     V_p = inv(1/v_bar*eye(Ns)+1/delta_i*diag(D(:,subblock_idx))*diag(D(:,subblock_idx))');
    V_p= inv(inv(diag(v_a))+1/delta_i*diag(D(:,subblock_idx))*diag(D(:,subblock_idx))');    
%     V_p = (1/sqrt(Ns))*dftmtx(Ns)*V_p*(1/sqrt(Ns))*dftmtx(Ns)';
    v_p = diag(V_p);
    
%     b = diag(V_p_);
    
    for subblock_idx = 1:subblock_num
        % 式22
        z1 = (1/sqrt(Ns))*fft(rx_data,Ns)-(1/sqrt(Ns))*fft(H_hat_list(:,subblock_idx),Ns).*((1/sqrt(Ns))*fft(ST_training,Ns));
        % 式30
        m_p = m_a + (1/sqrt(Ns))*dftmtx(Ns)'*diag(D(:,subblock_idx))'*V_p*(z1-diag(D(:,subblock_idx))*((1/sqrt(Ns))*fft(m_a,Ns)));
%         m_p = m_a + (1/sqrt(Ns))*dftmtx(Ns)'*diag(D(:,subblock_idx)')*inv(delta_i/v_bar*eye(Ns)+diag(D(:,subblock_idx))*diag(D(:,subblock_idx))')*(z1-diag(D(:,subblock_idx))*(1/sqrt(Ns))*dftmtx(Ns)*(m_a));
    end
    
    for idx = 1:Ns
        v_e(idx,1) = 1/(1/v_p(idx)-1/v_a(idx)); % 式32
        m_e(idx,1) = v_e(idx)*(m_p(idx)/v_p(idx)-m_a(idx)/v_a(idx)); % 式33
%         if abs(m_e(idx,1))>2
%             m_e(idx,1) = 0;
%         end
    end
%     v_e(v_e<0) = 0; % 外信息方差可能为负
    
    % 解映射 % 要传实数给turbo,否则会出现NaN,具体原因待察
    Le=zeros(1,block_symbol_len*2);
    Le(1:2:2*block_symbol_len)=(sqrt(8)*real(m_e(1:block_symbol_len))./v_e); % 式34 
    Le(2:2:2*block_symbol_len)=(sqrt(8)*imag(m_e(1:block_symbol_len))./v_e); % 式35
    

    
%     % 时域
%     H_hat = H_hat_list;
%     
%     % 信道矩阵
%     row=[H_hat(1,:).';  zeros((block_symbol_len-1)*rx_num,1)].';
%     col=[H_hat(1:1:h_L,:).' zeros(rx_num,size(rx_data,1)-h_L)].';    
%     H=toeplitz(col, row);  % 构造MIMO的toeplitz矩阵
%     
%     Ns = 1024; % 一个子块的长度
%     subblock_num = size(range_CE,1);
%     
%     m_a = soft_sym; % 式27
%     v_a = vn; % 式28
% %     v_bar = mean(v_a); % 式29上面的说明    
%     
%     % 式26(需要改成分段)为什么算出来是负的？应该主要是信道估计的问题
% %     delta_i = (mean(abs(rx_data).^2)-sum(abs(H_hat_list).^2)); % 如果第0次迭代就无法解调，主要是因为这里为负
%     delta_i = deltaNoise;
%     V_p = inv(inv(diag(v_a))+1/delta_i*H'*H); % 式2b
% %     a = diag((1/sqrt(Ns))*dftmtx(Ns)'*V_p*(1/sqrt(Ns))*dftmtx(Ns));
%     v_p = diag(V_p);
%     
%     
%     for subblock_idx = 1:subblock_num
%         % 式22
%         z1 = rx_data - conv(H_hat,ST_training);
%         % 式30
%         m_p = m_a + 1/delta_i*V_p*H'*(z1-H*m_a);
% %         m_p = m_a + (1/sqrt(Ns))*dftmtx(Ns)'*diag(D(:,subblock_idx)')*inv(delta_i/v_bar*eye(Ns)+diag(D(:,subblock_idx))*diag(D(:,subblock_idx))')*(z1-diag(D(:,subblock_idx))*(1/sqrt(Ns))*dftmtx(Ns)*(m_a));
%     end
%     
%     for idx = 1:Ns
%         v_e(idx,1) = 1/(1/v_p(idx)-1/v_a(idx)); % 式32
%         m_e(idx,1) = v_e(idx)*(m_p(idx)/v_p(idx)-m_a(idx)/v_a(idx)); % 式33
% %         if abs(m_e(idx,1))>2
% %             m_e(idx,1) = 0;
% %         end
%     end
% %     v_e(v_e<0) = 0; % 外信息方差可能为负
%     
%     % 解映射 % 要传实数给turbo,否则会出现NaN,具体原因待察
%     Le=zeros(1,block_symbol_len*2);
%     Le(1:2:2*block_symbol_len)=(sqrt(8)*real(m_e(1:block_symbol_len))./v_e); % 式34 
%     Le(2:2:2*block_symbol_len)=(sqrt(8)*imag(m_e(1:block_symbol_len))./v_e); % 式35

    
    %% 译码
    % 解交织
    LLR_a=(deint1000(Le,interleave))';        
    
    [bits_out, LLR_e]=conv_decoder(LLR_a.',[5 7],1);     % 假设是归零的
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











