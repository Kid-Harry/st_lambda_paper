function[ xPayload_all, xPayload_all_tx, msg, ST_training, interleave, Nb, DataConvEncInted, code_gen, block_symbol_len,punc]  = ...
    simulateDataGen_yang(tx_num, block_num, frame_num, ST_power, codeRate)

%% Modulation and Transmission Block
% Set parameters related to PSK modulation and the transmission block.  The
% block comprises three contiguous parts: training sequence, payload, and
% tail sequence.  All use the same PSK scheme. The training and tail
% sequences are used for equalization.  We create a local random stream
% with known state to be used by random number generators.

bitsPerSymbol = 2; % Number of bits per PSK symbol
M = 2.^bitsPerSymbol;  % PSK alphabet size (number of modulation levels)

ST_len = 256; % ST的周期
block_symbol_len = 1024; % 一个块包含多少个基带发送符号(block_symbol_len*bitsPerSymbol是固定2048个bit)
block_symbol_len = ceil(block_symbol_len/ST_len)*ST_len; % 基带发送符号数为T的倍数
Nc = block_symbol_len*bitsPerSymbol;

% 编码生成多项式
if codeRate == 1/2
    code_gen = [5 7];
    prate=1;    
    punc=1:Nc;   
elseif codeRate == 1/4
    code_gen = [3 5 5 7];
    prate=1;    
    punc=1:Nc;
% elseif codeRate == 1/7
%     code_gen = [7 7 3 3 3 5 5];
%     prate=1;    
%     punc=1:Nc;
elseif codeRate == 1/8
    code_gen = [7 7 3 3 3 5 5 7];
    prate=1;    
    punc=1:Nc;
% elseif codeRate == 2/3
%     code_gen = [5 7];
%     prate = 4/3;
%     punc=sort([1:2:Nc*prate 2:4:Nc*prate]); 
elseif codeRate == 3/4
    code_gen = [5 7];
    prate=6/4;  
    punc=sort([1:2:Nc*prate 2:6:Nc*prate]); %rate 3/4; puncturing pattern 111/100    
elseif codeRate == 7/8
    code_gen = [5 7];
    prate=14/8;  
    punc=sort([1:2:Nc*prate 2:14:Nc*prate]); %rate 7/8; puncturing pattern      
end
gen_len = size(dec2bin(code_gen),2);
codeRate = prate/length(code_gen); % 编码速率
nConvEncTail = gen_len-1;
Nb = Nc*codeRate-nConvEncTail;

    

pskmodObj = modem.pskmod('M', M, 'PhaseOffset', pi/4, ...
    'SymbolOrder', 'Gray', 'InputType', 'Integer'); % Modulator object
% pskdemodObj =  modem.pskdemod(pskmodObj);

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


% % 加载已有二进制数据
% load('./data_bits.mat');  % 发送数据二进制数据,用于计算误码
% data_bits = repmat(data_bits(1:1022),frame_num,1); % 发现性能跟生成数据可能有点关系，不知道是不是随机生成的某些数据会导致不收敛
% 随机生成二进制数据
data_bits = zeros(frame_num*Nb,tx_num);
for tx_idx = 1:tx_num
    for ii = 1: frame_num*Nb
        if rand(1)>0.5
            data_bits(ii,tx_idx) = 1;
        else
            data_bits(ii,tx_idx) = 0;
        end
    end
end

% save('data_bits.mat','data_bits');

%% 训练序列生成
ST_training = zeros(ST_len,1); % MIMO中的训练序列应该怎么设置？
for k = 1:ST_len
    % 参考 A. G. Orozco-Lugo, M. M. Lara, and D. C. McLernon, “Channel estimation using implicit training,” IEEE Trans. Signal Process., vol. 52, no. 1,pp. 240–254, Jan. 2004.
    % 参考 2021JOE Joint Message-Passing-Based Bidirectional Channel Estimation and Equalization With Superimposed Training for Underwater Acoustic Communications
    ST_training(k) = exp(1j*pi/ST_len*(k-1)^2);
end
ST_training = repmat(ST_training,ceil(block_symbol_len/ST_len),1);

% ST_training = (rand(block_symbol_len,1)-0.5)+(rand(block_symbol_len,1)-0.5)*1j;

flag_ST = 1;% 1为固定功率,2为可调功率
%     ST_power = 0.3; % 训练序列功率
data_power = 1; % 数据部分功率,如果这里功率改了,均衡器的功率也要改 
ST_training = ST_training*sqrt(ST_power);

%% 交织器
% 随机生成
interleave = randperm(Nc);
% load('./para/interleave.mat'); % 发现性能跟生成交织序列可能有点关系，不知道是不是随机生成的某些数据会导致不收敛

%% 发送数据生成
for tx_idx = 1:tx_num
    for frame_idx=1:frame_num
        % 分配二进制数据到每个帧 每个块 每个发送通道
        for block_idx = 1:block_num
            msg(:,block_idx,tx_idx,frame_idx)=data_bits(Nb*(block_num*frame_idx-block_idx)+(1:Nb),tx_idx);
        end
        
        %卷积编码
        for block_idx = 1:block_num
            DataConvEnc(:,block_idx)=conv_encoder(double(msg(:,block_idx,tx_idx,frame_idx)),code_gen,1);
            DataConvEnc_punc(:,block_idx) = DataConvEnc(punc,block_idx);
        end
        
        %交织
        for block_idx = 1:block_num
            DataConvEncInted(:,block_idx,tx_idx,frame_idx) = int1000(DataConvEnc_punc(:,block_idx),interleave);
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
    end
end



end
