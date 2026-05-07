function[ xPayload_all, xPayload_all_tx, msg, ST_training, interleave, block_bit_len, DataConvEncInted, rxSig]  = ...
    simulateDataGen_pass(tx_num, block_num, frame_num, ST_power, Fnyq, rolloff)

%% Modulation and Transmission Block
% Set parameters related to PSK modulation and the transmission block.  The
% block comprises three contiguous parts: training sequence, payload, and
% tail sequence.  All use the same PSK scheme. The training and tail
% sequences are used for equalization.  We create a local random stream
% with known state to be used by random number generators.
% Fnyq = 6e3;                 % Nyquist Symbol rate;
Tsym = 1/Fnyq;          % Symbol period (s)
bitsPerSymbol = 2; % Number of bits per PSK symbol
M = 2.^bitsPerSymbol;  % PSK alphabet size (number of modulation levels)
nPayload = 1024;  % Number of payload symbols

Fc = 12e3;       % Carrier frequency (Hz)
% nSymFilt = 8;  % Number of symbol periods spanned by each filter
osfFilt = 16;  % Oversampling factor for filter (samples per symbol)
Tsamp = Tsym/(osfFilt); % TX signal sample period (s)
Fs = 1/Tsamp;   % Sampling frequency

nSymb16 = nPayload*block_num;
SPS = 16;         % 一个FTN符号占用的采样点数
mu = SPS / osfFilt; % 加速因子
nTrain = 256;
nTrainBP = nTrain * SPS;  %length of trainning seq

Tmax = 50e-3 ;                                             %保护间隔长度
nZeros = round(Tmax*Fs);                   %保护间隔点数

% lendata = nTrain + nPayload;
% nCRC = 14;
nConvEncTail = 2;
% nData = nPayload - nCRC- nConvEncTail;%1008

pskmodObj = modem.pskmod('M', M, 'PhaseOffset', pi/4, ...
    'SymbolOrder', 'Gray', 'InputType', 'Integer'); % Modulator object
% pskdemodObj =  modem.pskdemod(pskmodObj);
% hStream = RandStream.create('mt19937ar', 'seed', 'shuffle' );

HFM_fall = hfm( Fc - Fnyq/2, Fc + Fnyq/2, nTrainBP, Fs ,0)*sqrt(2/5)*5/4;
HFM_rise = hfm( Fc - Fnyq/2, Fc + Fnyq/2, nTrainBP, Fs ,1)*sqrt(2/5)*5/4;

%% Transmit/Receive Filters
% Create interpolator and decimator filter objects containing information
% about the transmit and receive filters (hDTxFilt and hDRxFilt).  Each
% filter has a square-root raised cosine frequency response, implemented
% with an FIR structure.
%
% The transmit and receive filters incorporate upsampling and downsampling,
% respectively, and both use an efficient polyphase scheme (see the script
% commadapteqloop.m for more information).  These multirate filters retain
% state from one transmission block to the next, like the channel object
% (see <commadapteq.html#4 Simulation 1: Linear Equalization for Frequency-flat Fading>
% below).
%
% The peak value of the impulse response of the filter cascade is 1.  The
% transmit filter uses a scale factor to ensure unit transmitted power.
%
% Filter parameters

ST_len = 64; % ST的周期
block_symbol_len = 1024; % 一个块包含多少个基带发送符号
block_symbol_len = ceil(block_symbol_len/ST_len)*ST_len; % 基带发送符号数为T的倍数
block_bit_len = block_symbol_len*bitsPerSymbol/nConvEncTail-nConvEncTail;

% 加载已有二进制数据
load('./data_bits.mat');  % 发送数据二进制数据,用于计算误码
data_bits = repmat(data_bits(1:1022),frame_num,1); % 发现性能跟生成数据可能有点关系，不知道是不是随机生成的某些数据会导致不收敛
% % 随机生成二进制数据
% data_bits = zeros(frame_num*block_bit_len,tx_num);
% for tx_idx = 1:tx_num
%     for ii = 1: frame_num*block_bit_len
%         if rand(1)>0.5
%             data_bits(ii,tx_idx) = 1;
%         else
%             data_bits(ii,tx_idx) = 0;
%         end
%     end
% end

% save('data_bits.mat','data_bits');

% 训练序列生成

ST_training = zeros(ST_len,1); % MIMO中的训练序列应该怎么设置？
for k = 1:ST_len
    % 参考 A. G. Orozco-Lugo, M. M. Lara, and D. C. McLernon, “Channel estimation using implicit training,” IEEE Trans. Signal Process., vol. 52, no. 1,pp. 240–254, Jan. 2004.
    % 参考 2021JOE Joint Message-Passing-Based Bidirectional Channel Estimation and Equalization With Superimposed Training for Underwater Acoustic Communications
    ST_training(k) = exp(1j*pi/ST_len*(k-1)^2);
end
ST_training = repmat(ST_training,ceil(block_symbol_len/ST_len),1);


flag_ST = 1;% 1为固定功率,2为可调功率
%     ST_power = 0.3; % 训练序列功率
data_power = 1; % 数据部分功率,如果这里功率改了,均衡器的功率也要改
ST_training = ST_training*ST_power;

% 交织器
% 随机生成
% interleave = randperm(2*block_bit_len+2*nConvEncTail);
load('./para/interleave.mat'); % 发现性能跟生成交织序列可能有点关系，不知道是不是随机生成的某些数据会导致不收敛


% 降同步头
Preamble =[HFM_fall;zeros(nZeros,1);HFM_rise];
for tx_idx = 1:tx_num
    tx_data(:,tx_idx)=Preamble;
end

for tx_idx = 1:tx_num
    for frame_idx=1:frame_num
        % 分配二进制数据到每个帧 每个块 每个发送通道
        for block_idx = 1:block_num
            msg(:,block_idx,tx_idx,frame_idx)=data_bits(block_bit_len*(block_num*frame_idx-block_idx)+(1:block_bit_len),tx_idx);
        end
        
        %卷积编码
        for block_idx = 1:block_num
            DataConvEnc(:,block_idx)=conv_encoder(double(msg(:,block_idx,tx_idx,frame_idx)),[5 7],1);
        end
        
        %交织
        for block_idx = 1:block_num
            DataConvEncInted(:,block_idx,tx_idx,frame_idx) = int1000(DataConvEnc(:,block_idx),interleave);
        end
        
        % 两个二进制转四进制
        for block_idx = 1:block_num
            DataConvEncDec(:,block_idx) = convert2dec(DataConvEncInted(:,block_idx,tx_idx,frame_idx).');
        end
        
        %符号映射
        xPayload = modulate(pskmodObj, DataConvEncDec);  % Payload symbols
        xPayload_all(:,frame_idx,tx_idx) = xPayload;
        
        % 功率设置
        if flag_ST == 1
            xPayload_all(:,frame_idx,tx_idx) = data_power * xPayload_all(:,frame_idx,tx_idx);
            
        else
            xPayload_all(:,frame_idx,tx_idx) = data_power .* xPayload_all(:,frame_idx,tx_idx);
            
        end
        % 叠加训练序列ST
        xPayload_all_tx(:,frame_idx,tx_idx) = xPayload_all(:,frame_idx,tx_idx) + ST_training;
        %         xPayload_all_tx(:,frame_idx,tx_idx) = xPayload_all_tx(:,frame_idx,tx_idx)/sqrt(mean(abs(xPayload_all_tx(:,frame_idx,tx_idx)).^2));
        %         max(abs(xPayload_all_tx(:,frame_idx,tx_idx)).^2)/mean(abs(xPayload_all_tx(:,frame_idx,tx_idx)).^2)
        
        % 手动生成成形滤波器
        delay = 64;
        BETA = rolloff; % 滚降系数
        SPAN = 8; % 滤波器长度, 8个符号长度, 阶数为SPS*SPAN
        SPS = 16; % SamplesPerSymbol, 1个符号16个采样点
        SHAPE = 'sqrt'; % 平方根升余弦滤波器
        h = rcosdesign(BETA, SPAN, SPS, SHAPE);
        k=3.69;
        h=h*k;
        h = h.';
        len = length(xPayload_all_tx(:,frame_idx,tx_idx));
        up = zeros(len, SPS); % 零插值, 1个输入点会扩展为16个点
        up(:, 1) = xPayload_all_tx(:,frame_idx,tx_idx);
        up = reshape(up.', SPS*len, 1);
        up = [up; zeros(delay,1)]; % 输入数据尾部补零
        txSig_ = filter(h, 1, up);
        txSig = txSig_(delay+1:end);
        
        t16 = (0:1/Fs:(nSymb16*Tsym*mu)-1/Fs).';
        carrier = exp(1i*2*pi*Fc*t16)*sqrt(2/5);%sqrt(2)*
        
        % Frequency upconvert to passband.l
        xUp = real(txSig.*carrier);
        
        % 控制幅度
        xUp = xUp/sqrt(mean(abs(xUp).^2))*sqrt(mean(abs(HFM_rise).^2));
        
        xFrame(:,tx_idx)=[zeros(nZeros,1);xUp;zeros(nZeros,1);HFM_rise];
        
        tx_data=[tx_data;xFrame];
        
        
    end
end

% 保存用于通信机发送的数据
% wave = [];
flag_save_tx = 0; % 是否保存发送数据
for tx_idx = 1:tx_num
    tx(:,tx_idx) = round(tx_data(:,tx_idx)*983 + 32768);    
    
    tx_range = 1;
    tx(:,tx_idx) = round(tx(:,tx_idx)*tx_range);
    if flag_save_tx == 1
        wave_tmp16 = tx(:,tx_idx);
        wave_tmp16(wave_tmp16>65535) = 65535;
        wave_tmp16(wave_tmp16<0) = 0;
        
        fid=fopen(['ST_',num2str(tx_num),'T_',num2str(block_num),'B_txdata_128k_12k',num2str(tx_idx),'_range',num2str(tx_range),'.bin'],'w');
        fwrite(fid,wave_tmp16,'unsigned short');
        
        fclose(fid);
    end
end
tx = tx - 32768;
rx_num = 1;
rxSig = tx;
rxSig = [zeros(100000,rx_num);rxSig;zeros(100000,rx_num)]; % 前后补零

end
