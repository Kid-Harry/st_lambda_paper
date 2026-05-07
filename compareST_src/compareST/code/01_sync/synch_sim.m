function [base_all,baseTail_all, noise_var] = synch_sim(compensationData,frame_num,ch_num,block_num,osfFilt,SPSperFTNsym,CHIndex,minPeak,mu,Fnyq,Fc,Fs,rolloff,flagFigure)

load('./para/farrow_filter.mat');% 多普勒估计参数
% Fnyq = 8e3;      % 符号率
% Tsym = 1/Fnyq;          % 符号率
% Tsamp = Tsym/(osfFilt); % 符号周期
% Fs = 1/Tsamp;    % 采样率
Tmax = 50e-3;                       %保护间隔长度
nZeros = round(Tmax*Fs);            %保护间隔点数
nPayload = 1024;  % 数据符号数
nTrain = 256;     % HFM基带符号数
% block_num = 1;       % 数据块数目
nTrainBP = nTrain * SPSperFTNsym; % 同步信号采样点数
nSymb = nPayload*block_num; % 一帧数据符号数
lenSymb = nSymb*SPSperFTNsym ;               % 一帧数据采样点数
lenFrame = nSymb*SPSperFTNsym + nTrainBP + 2*nZeros; % HFM+保护间隔+数据+保护间隔
lenFrameExt = lenFrame + 1.5*nTrainBP ;      % HFM+保护间隔+数据+保护间隔+1.5HFM长

% CurrIdx = 1;     
dest1 = zeros(8,1);
dest2 = zeros(8,1);
dest3 = zeros(8,1);
StartIdx  = zeros(8,frame_num);
CurrIdx = ones(8,1); % 表示当前找到的同步点
out = zeros(lenFrameExt,8);
rxFrame = zeros(lenSymb+nZeros,ch_num);

doppler_factor = zeros(frame_num,ch_num);
% doppler_factor_re = zeros(frame_num,ch_num);
factor_mean = zeros(ch_num,1);


% 通带数据处理,对每个通道找帧同步点
base_all = zeros(nSymb,ch_num,frame_num);
basedev_all = zeros(nSymb,ch_num,frame_num);
data = [];

for frame_idx = 1:frame_num
    for CH = 1:ch_num

        chIndex = CHIndex(CH);
        if frame_idx==1
            % 找降同步头
            dest1(chIndex) = QSPK_Syn_CD_128k(compensationData(CurrIdx(chIndex):end,chIndex),0,minPeak,Fs,nTrainBP,Fc,Fnyq);
            % 找当前帧的同步点
            StartIdx(chIndex,frame_idx) = CurrIdx(chIndex) + dest1(chIndex) + nTrainBP/2 + nZeros;   %滑动窗口提前nTrainBP/2  % 按照曹鼎的程序，这里有个1(186行)
            dest2(chIndex) = QSPK_Syn_CD_128k(compensationData(StartIdx(chIndex,frame_idx):end,chIndex),1,minPeak,Fs,nTrainBP,Fc,Fnyq);
            CurrIdx(chIndex) = StartIdx(chIndex,frame_idx) + dest2(chIndex); % 当前帧的同步点
        else
            % 找当前帧的同步点
            StartIdx(chIndex,frame_idx) = CurrIdx(chIndex) + lenFrame - nTrainBP/2; % SyncLoc记录了升HFM的同步点(即所有帧头的同步点)
            dest2(chIndex) = QSPK_Syn_CD_128k(compensationData(StartIdx(chIndex,frame_idx):end,chIndex),1,minPeak,Fs,nTrainBP,Fc,Fnyq);
            CurrIdx(chIndex) = StartIdx(chIndex,frame_idx) + dest2(chIndex); % 当前帧的同步点
        end

        % 通带信号多普勒估计(先找到下一帧的同步点)
        StartIdx(chIndex,frame_idx) = CurrIdx(chIndex) + lenFrame - nTrainBP/2;
        dest3(chIndex) = QSPK_Syn_CD_128k(compensationData(StartIdx(chIndex,frame_idx):end,chIndex),1,minPeak,Fs,nTrainBP,Fc,Fnyq);
        timeshift =  (dest3(chIndex) - nTrainBP/2); % 这里为什么要这样估计？

        % 多普勒补偿
        factor = timeshift/lenFrame;
        doppler_factor(frame_idx,chIndex)= factor; 
        if (frame_idx>1)
            % 对比当前估计的多普勒因子和平均相比是否差太多(主要是因为同步点没找准),
            % 如果相差太多则使用均值来补偿,否则直接补偿,
            % 不过这里的均值计算可能有问题。
            % factor_mean(chIndex) = sum(doppler_factor_re(:,chIndex))/(n);%多普勒因子的均值 
            factor_mean(chIndex) = mean(doppler_factor_re(:,chIndex));

            if((abs((factor+10e-6)-(factor_mean(chIndex)+10e-6))/abs(factor_mean(chIndex)+10e-6))>3)  
                % 异常点
                %  doppler_factor(nFrame,ch)= factor;      
                factor =  factor_mean(chIndex);  % 多普勒因子
                rxFrameExt = compensationData(CurrIdx(chIndex) + (1:lenFrameExt),chIndex);
                out(:,chIndex)=far_filter(rxFrameExt,factor,farrow_filter,5,8,4,lenFrameExt).';% farrow结构重采样多普勒补偿   
            else
                % 正常补偿
                doppler_factor(frame_idx,chIndex)= factor;  % 多普勒因子
                rxFrameExt = compensationData(CurrIdx(chIndex) + (1:lenFrameExt),chIndex);
                out(:,chIndex)=far_filter(rxFrameExt,factor,farrow_filter,5,8,4,lenFrameExt).';% farrow结构重采样多普勒补偿
            end
        else
             rxFrameExt = compensationData(CurrIdx(chIndex) + (1:lenFrameExt),chIndex);
             out(:,chIndex)=far_filter(rxFrameExt,factor,farrow_filter,5,8,4,lenFrameExt).';% farrow结构重采样多普勒补偿
        end
        doppler_factor_re(frame_idx,chIndex)= factor;  % 多普勒因子        
        % 对于多普勒补偿后的数据,直接按采样点数位置,把数据部分提取出来
        SPS = 16;
        rxFrame(:,chIndex) = out( nTrainBP + nZeros  -SPS*60 + (1:lenSymb+nZeros),chIndex);
        
%         rxFrame(:,chIndex) = out( nTrainBP + nZeros  + (1:lenSymb+nZeros),chIndex);
    end
    
%     flagFigure = 1;
    if flagFigure == 1 
        data(:,frame_idx) = rxFrameExt((nTrainBP + nZeros):nSymb*SPSperFTNsym + nTrainBP + 2*nZeros);
        data_fft = fft(data(:,frame_idx));
        length_data_fft = ceil(length(data_fft)/2);
        figure();plot(128*10e3/length(data_fft)*(1:length_data_fft),abs(data_fft(1:length_data_fft)));
        xlabel('频率/Hz');ylabel('幅度');
    end

    rxFrame = rxFrame(:,CHIndex);
    % 处理直接加载的补偿数据, 提取基带信号(另外返回噪声功率PV)
    [base_all(:,:,frame_idx),baseTail_all(:,:,frame_idx),~] = QPSK_BaseData_CD_128k(rxFrame, mu, SPSperFTNsym,osfFilt, block_num,Fc,Fnyq,rolloff);

    % 噪声和信噪比估计
    [base_noise_all,~,~] = QPSK_BaseData_CD_128k(compensationData(500+(1:length(rxFrame))), mu, SPSperFTNsym,osfFilt, block_num,Fc,Fnyq,rolloff);    
    noise_var = mean(abs(base_noise_all).^2);
    signal_var = mean(abs(base_all(:,:,frame_idx)).^2);    
    SNR_dB = 10*log10((signal_var-noise_var)/noise_var);
    
%     % 是否归一化
%     %basedev = base;
%     for ch_idx = 1:ch_num
%         basedev_all(:,ch_idx,frame_idx) = base_all(:,ch_idx,frame_idx)/max(abs(base_all(:,ch_idx,frame_idx)));      % 数据部分   % 对于自适应算法,可能需要归一化
%         baseTail_all(:,ch_idx,frame_idx) = baseTail_all(:,ch_idx,frame_idx)/max(abs(base_all(:,ch_idx,frame_idx))); % 数据部分后的补零部分
%     end
%     PV = PV/mean(max(abs(base_all(:,:,frame_idx)))); % 噪声功率也归一化 20210509 kun**
    
end
% 与同步点相关,上一次测试结束,在最后一帧最后一个升HFM之后
for CH = 1:ch_num
    chIndex = CHIndex(CH);
    CurrIdx = (StartIdx+dest3(chIndex))+nTrainBP + 2*nZeros; % 跳过数据部分(但如果多普勒比较严重的话可能有问题,可能会跳过数据部分)
end


if flagFigure == 1
    data_sum = sum(data,2);
    data_fft = fft(data_sum);
    length_data_fft = ceil(length(data_fft)/2);
    figure();plot(128*10e3/length(data_fft)*(2:length_data_fft),abs(data_fft(2:length_data_fft)));
    xlabel('频率/Hz');ylabel('幅度');
end





