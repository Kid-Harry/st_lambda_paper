function [base,baseTail,PV] = QPSK_BaseData_CD_128k(rxFrame, mu, SPSperFTNsym,osfFilt, block_num,Fc,Fnyq, rolloff)
% osfFilt 过采样因子,96k时为16,120k时为20

%     Fc = 12e3;       % Carrier frequency (Hz)
%     Fnyq = 8e3;      % Nyquist Symbol rate;
    Tsym = 1/Fnyq;          % Symbol period (s)
    
    Tsamp = Tsym/(osfFilt); % TX signal sample period (s)
    Fs = 1/Tsamp;   % Sampling frequency
    
    Tmax = 50e-3;                       %保护间隔长度
    nZeros = round(Tmax*Fs);            %保护间隔点数
    nPayload = 1024;  % Number of payload symbols
    % block_num = 1;
    nSymb = nPayload*block_num;
    
    % 成形滤波: 
    % SPSperFTNsym 两个符号间的间隔
    % osfFilt  每个符号长度内,采样多少个点(SPSperFTNsym/osfFilt即为加速因子)
    % nSymFilt 扩展多少个符号(一个符号可以看做是一个单位码元长度)
%     rolloff = 0.2;  % Rolloff factor
    nSymFilt = 8;  % Number of symbol periods spanned by each filter
    orderFilt = nSymFilt*osfFilt;  % Filter order (number of taps - 1)

    
    hTxFilt = fdesign.interpolator(SPSperFTNsym, 'Square Root Raised Cosine', ...%osfFilt:InterpolationFactor; 'SRRC':PULSESHAPINGRESPONSE
        osfFilt, 'N,Beta', orderFilt, rolloff);%osfFilt:the samples per symbol;
    hRxFilt = fdesign.decimator(SPSperFTNsym, 'Square Root Raised Cosine', ...
        osfFilt, 'N,Beta', orderFilt, rolloff);
    % hDTxFilt = design(hTxFilt,'SystemObject',true);
    warning off;
    hDTxFilt = design(hTxFilt);
    hDRxFilt = design(hRxFilt);
    warning on;
    hDTxFilt.PersistentMemory = true; 
    hDRxFilt.PersistentMemory = false;
    
    % 匹配滤波时延 160
    filterDelay = (length(hDTxFilt.Numerator) + length(hDRxFilt.Numerator) - 2)/2;
    
    % 带通滤波
%         Wp = [7*10e2 17*10e2]/(Fs/2); Ws = [6.5*10e2 17.5*10e2]/(Fs/2); 
%         Rp = 3; Rs = 40;
%         [n,Wn] = buttord(Wp,Ws,Rp,Rs);  % Gives minimum order of filter
%         [a,b] = butter(n,Wn);         % Butterworth filter design
%         y=filter(b,a,real_match); %y即为滤波结果
%         for rx_idx = 1:size(rxFrame,2)
%             Wp = [7*10e2 17*10e2]/(Fs/2); Ws = [6.5*10e2 17.5*10e2]/(Fs/2); 
%             Rp=3; Rs=30;
%             [n,Wn]=cheb2ord(Wp,Ws,Rp,Rs);
%             [b1,a1]=cheby2(n,Rs,Wn);
%             rxFrame(:,rx_idx)=filter(b1,a1,rxFrame(:,rx_idx));
%         end
        
%         % 带外滤波
%         for rx_idx = 1:size(rxFrame,2)
%             Wp = [18.5*10e2 30*10e2]/(Fs/2); Ws = [18*10e2 30.5*10e2]/(Fs/2); 
%             Rp=3; Rs=55;
%             [n,Wn]=cheb2ord(Wp,Ws,Rp,Rs);
%             [b1,a1]=cheby2(n,Rs,Wn);
%             out_band(:,rx_idx)=filter(b1,a1,rxFrame(:,rx_idx));
%         end
%         figure;plot(out_band(1:24624,2));
%         figure;plot(rxFrame(1:24624,2))
%         figure(); spectrogram(out_band(:,2), kaiser(256,5), 220, 512, Fs, 'yaxis');
    
    ch_num = size(rxFrame,2);% 通道数
    t = (0:1/Fs:((nSymb+nZeros/SPSperFTNsym)*Tsym*mu)-1/Fs)';
    t=repmat(t,1,ch_num);
    xDown=rxFrame.*exp(-1i*2*pi*Fc*t);    
    
%     filtSig = filter(hDRxFilt, xDown);  % Receive filter

    
    
    % 接收数据
    rx_real = rxFrame.*cos(2*pi*Fc*t);
    rx_imag = rxFrame.*(-sin(2*pi*Fc*t));    
    BETA = rolloff;                                    % 滚降系数
    SPAN = 8;                                       % 滤波器长度, 8个符号长度, 阶数为SPS*SPAN
    SPS = 16;                                       % SamplesPerSymbol, 1个符号16个采样点
    SHAPE = 'sqrt';                                 % 平方根升余弦滤波器
    h = rcosdesign(BETA, SPAN, SPS, SHAPE);
    h = h.';
%   h = h/max(h);                                   % 最大值归一化, 滤波输出时比较接近输入值
%	figure; stem(h);
    N = SPS*SPAN;
    delay = N/2;
    
    for ch_idx = 1:ch_num
        rx_real_tmp = [rx_real(:,ch_idx); zeros(delay,1)];
        rx_imag_tmp = [rx_imag(:,ch_idx); zeros(delay,1)];
        real_match = filter(h, 1, rx_real_tmp);
        imag_match = filter(h, 1, rx_imag_tmp);
        
%         % 频谱
%         figure(); spectrogram(rxFrame(:,1), kaiser(256,5), 220, 512, Fs, 'yaxis'); 
%         rx_match = real_match+1i*imag_match;
%         figure(); spectrogram(rx_match(1:size(t,1)).*exp(1i*2*pi*Fc*t(:,1)), kaiser(256,5), 220, 512, Fs, 'yaxis'); 

        real_match = real_match(delay+1:end);
        imag_match = imag_match(delay+1:end);
        
        % 降采样
        rx_base_real = reshape(real_match, SPS, length(real_match)/SPS).';
        rx_base_real = rx_base_real(:,1);
        rx_base_imag = reshape(imag_match, SPS, length(real_match)/SPS).';
        rx_base_imag = rx_base_imag(:,1);
        filtSig(:,ch_idx) = rx_base_real + 1i*rx_base_imag;
    end
    
%     % 带外噪声
%     rx_real = out_band.*cos(2*pi*24000*t);
%     rx_imag = out_band.*(-sin(2*pi*24000*t));    
%     for ch_idx = 1:ch_num
%         rx_real_tmp = [rx_real(:,ch_idx); zeros(delay,1)];
%         rx_imag_tmp = [rx_imag(:,ch_idx); zeros(delay,1)];
%         real_match = filter(h, 1, rx_real_tmp);
%         imag_match = filter(h, 1, rx_imag_tmp);
%         
% %         % 频谱
% %         figure(); spectrogram(rxFrame(:,1), kaiser(256,5), 220, 512, Fs, 'yaxis'); 
% %         rx_match = real_match+1i*imag_match;
% %         figure(); spectrogram(rx_match(1:size(t,1)).*exp(1i*2*pi*Fc*t(:,1)), kaiser(256,5), 220, 512, Fs, 'yaxis'); 
% 
%         real_match = real_match(delay+1:end);
%         imag_match = imag_match(delay+1:end);
%         
%         % 降采样
%         rx_base_real = reshape(real_match, SPS, length(real_match)/SPS).';
%         rx_base_real = rx_base_real(:,1);
%         rx_base_imag = reshape(imag_match, SPS, length(real_match)/SPS).';
%         rx_base_imag = rx_base_imag(:,1);
%         out_band_base(:,ch_idx) = rx_base_real + 1i*rx_base_imag;
%     end
    
    
    
    baseDelay = floor(filterDelay/hDRxFilt.DecimationFactor);
    baseDelay = 0; % 2022.03.22kun:可能保留前面一部分数据对均衡效果更好
    base = filtSig(baseDelay+(1:nSymb),:);
    
    baseTail = filtSig(baseDelay+nSymb+(1:floor(nZeros/SPSperFTNsym)-baseDelay),:);
    
    % 计算PV
    noise=xDown(end:-1:end-2000,:);
    PV=sum(sum(abs(noise).^2)/length(noise))/ch_num;
    

    
    
end
