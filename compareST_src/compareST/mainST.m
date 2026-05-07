
clc;clear;dbstop if error;

ST_power_list = 0.1:0.1:2.2;
% ST_power_list = 0.5;
 
for ST_power_idx = 1:length(ST_power_list)
ST_power = ST_power_list(ST_power_idx);

warning off;
rmpath('./code/00_algorithm');rmpath('./code/01_sync');rmpath('./code/02_frame');
rmpath('./code/03_equalizer');rmpath('./code/04_decoder');rmpath('./code/05_check');
rmpath('./code/06_other'); rmpath('./code/07_channel_estimation');
warning on;
addpath('./code/00_algorithm');
addpath('./code/01_sync');addpath('./code/02_frame');
addpath('./code/03_equalizer');addpath('./code/04_decoder');addpath('./code/05_check');
addpath('./code/06_other'); addpath('./code/07_channel_estimation');

%% 生成基带数据
flag_data = 1; % 1基带仿真 2通带仿真 3水池数据
tx_num = 1; 
block_num = 1; % 数据块数目
frame_num = 10; % 帧数
% ST_power = 0.36; % 训练序列的功率  

codeRate = 3/4;
SNRdB = 11;

%% 均衡
flagLMMSE = 1;
flagLMMSE2 = 0;
flagLMMSE_TDM = 0;

iter_num = 30;
bits_err_lmmse = zeros(iter_num+1,frame_num);
bits_err_lmmse2 = zeros(iter_num+1,frame_num);
bits_err_lmmse_tdm = zeros(iter_num+1,frame_num);

for frame_idx = 1:frame_num
    fprintf('\n第%d帧数据\n', frame_idx);
    
    % 过信道
    if flag_data == 1 % 基带
        if frame_idx == 1
            if flagLMMSE_TDM == 0
                [ xPayload_all, xPayload_all_tx, msg ,ST_training, interleave, block_bit_len, DataConvEncInted, code_gen, block_symbol_len,punc] = ...
                    simulateDataGen(tx_num,block_num, frame_num, ST_power,codeRate);
            else
                [ xPayload_all, xPayload_all_tx, msg ,ST_training, interleave, block_bit_len, DataConvEncInted, code_gen, data_symbol_len] = ...
                    simulateDataGen_TDM(tx_num,block_num, frame_num);
            end
        end
        
        flag_channel = 3;
        if flag_channel == 1
            % 2021JOE_yang图13的信道
            h = [0.044;0.064;0.127;0.295;0.641;0.432;0.162;0.129;0.121;0.257;...
                0.361;0.194;0.075;0.030;-0.00929;-0.0722;-0.100;-0.04;-0.0076;0.0038;...
                0.0153;0.0384];
            
            %             h = zeros(120,1); % 对于单位冲激响应,当抽头超过一定值时(大概是66),LS(W1024)算法基本不收敛
            %             h(1) = 1;
            
            %             h = randn(50,1);
            
            h_L = length(h);
            rx_data = conv(xPayload_all_tx(:,frame_idx), h);
            
           
            
        elseif flag_channel == 2
            % 仿真信道设置
            h_L = 120;
            L=120;    % 实际抽头数
            SPS = 16;
            Tsym = (1/6)*1e-3; % Symbol period (s)
            Tsamp = Tsym/SPS; % TX signal sample period (s)
            Fs = 1/Tsamp;   % Sampling frequency
            idxTaps = randperm(h_L);        % before matlab 2012a
            idxTaps = sort(idxTaps(1:L));  % before matlab 2012a
            idxTaps = idxTaps - idxTaps(1)+1; % Move the first mu   ltipath to 0 delay
            DPS = exp(-3*idxTaps/h_L);% power in each tap: Delay Power Spectrum
            DPS = DPS/sum(DPS);             % Normalize
            Ampath = sqrt(DPS);             % Amplitude of each path
            SymbolRate = Fs;            % Sampling Rate
            Ts = 1/SymbolRate;         % Symbol period
            Tau = (idxTaps-1)* Ts;  % tap delay in s
            PdB = 10*log10(DPS);		% Delay Power Spectrum in dB
            Fdop = 5;                   % Quasi-static channels
            warning off;
            ch = rayleighchan(Ts, Fdop, Tau, PdB);
            ch.StorePathGains = 1;    % Flag to store pat gain
            ch.StoreHistory = 1;      % Flag to store path gain
            warning on;
            ch.MaxDopplerShift = 0; % 不置零的话就会有多普勒效应
            
            rx_data = filter(ch, [xPayload_all_tx(:,frame_idx);zeros(h_L-1,1)]);
        elseif flag_channel == 3
            
%             h = zeros(120,1);
%             h(1:60) = randn(60,1)+1j*randn(60,1); 
            h_L = 120;
            h = randn(h_L,1)+1j*randn(h_L,1); 
            rx_data = conv(xPayload_all_tx(:,frame_idx), h);

        elseif flag_channel == 4 % 还没写好
            
            % 信道生成(参数参考channel_simulator.m)
            load('.\para\acoustic_channel_simulator_code\example_channel.mat', 'hmat', 'dt', 'df')
            
            
        end
    elseif flag_data==2 % 通带
        if frame_idx == 1
            
            flagFigure = 0;
            rx_num = 1;
            osfFilt = 16;
            SPSperFTNsym = 16;
            CHIndex = [1];
            minPeak = 0.1;
            mu = 1;
            Fc = 12e3;
            % 方案1
            Fnyq = 6e3;
            Fs = 96e3;
            %             % 方案2
            %             Fnyq = 8e3;
            %             Fs = 128e3;
            
            rolloff = 0.2;
            
            % 生成接收数据
            [ xPayload_all, xPayload_all_tx, msg ,ST_training, interleave, block_bit_len, DataConvEncInted, rxSig] = ...
                simulateDataGen_pass(tx_num, block_num, frame_num, ST_power, Fnyq, rolloff);
            
            % 过信道
            h = zeros(120,1);
            h(1) = 1;
            h(64) = 1;
            h_L = length(h);
            rxSig = rxSig/32768;
            rxSig = conv(rxSig, h);
            
            
            [rx_data_all, rx_data_tail_all, deltaNoise] = ...
                synch_sim(rxSig,frame_num,rx_num,block_num,osfFilt,SPSperFTNsym,CHIndex,minPeak,mu,Fnyq,Fc,Fs,rolloff,flagFigure);
        end
        rx_data = rx_data_all(:,1,frame_idx);
    else % 水池数据
        if frame_idx == 1
            flagFigure = 0;
            rx_num = 1;
            osfFilt = 16;
            SPSperFTNsym = 16;
            CHIndex = [1];
            minPeak = 0.08;
            mu = 1;
            Fc = 12e3;
            Fnyq = 6e3;
            Fs = 96e3;
            
            rolloff = 0.2;
            
            h_L = 120;
            
%             filename = './data/20220808154322691.bin'; ST_power = 1; % 25dB 这个数据效果好,可能主要是信道简单
%                         filename = './data/20220808160052341.bin'; ST_power = 1; % 42dB
                                    filename = './data/20220808161124639.bin'; ST_power = 1; % 38dB
%                         filename = './data/20220808161805975.bin'; ST_power = 1; % 信噪比太低(找不到同步头)
%                         filename = './data/20220808161826806.bin'; ST_power = 1; % 17dB
            
%             filename = './data/20220808162803361_ST0.5.bin'; ST_power = 0.5; % 31dB
%             filename = './data/20220808162830903_ST1.bin'; ST_power = 1; % 29dB
%             filename = './data/20220808162846983_ST1.5.bin'; ST_power = 1.5; % 27dB
%             filename = './data/20220808162903091_ST2.bin'; ST_power = 2; % 25dB
            
            % 生成接收数据
            [ xPayload_all, xPayload_all_tx, msg ,ST_training, interleave, block_bit_len, DataConvEncInted, ~] = ...
                simulateDataGen_pass(tx_num, block_num, frame_num, ST_power, Fnyq, rolloff);
            
            rxSig = ReadIOAmodemData(filename); % 四通道读取数据
            rxSig = rxSig(1,:).'; % 一个通道的数据
            rxSig = rxSig/32768;
            [rx_data_all, rx_data_tail_all, deltaNoise] = ...
                synch_sim(rxSig,frame_num,rx_num,block_num,osfFilt,SPSperFTNsym,CHIndex,minPeak,mu,Fnyq,Fc,Fs,rolloff,flagFigure);
            
        end
        rx_data = [rx_data_all(:,1,frame_idx);rx_data_tail_all(:,1,frame_idx)];
    end
    
    % 加噪
    if flag_data ~= 3
        % 仿真加噪
        
        
%         SNRdB = SNR_idx;
        
        SNR = 10^(SNRdB/10);
        flag_noise = 2;
        if flag_noise == 1
            rx_data_noise = awgn(rx_data, SNRdB, 'measured');
            %         rx_data_noise = awgn(rx_data, SNRdB);
            deltaNoise = mean(abs(rx_data_noise - rx_data).^2);
        else
            noise  = randn(size(rx_data,1),1)+1j*randn(size(rx_data,1),1);
            sig_var = mean(abs(rx_data).^2); % 信号功率
            
            %         block_symbol_len = 1024;
            %         noise(1:block_symbol_len/4) = noise(1:block_symbol_len/4)*2;
            %         noise(block_symbol_len/2+(1:block_symbol_len/4)) = noise(block_symbol_len/2+(1:block_symbol_len/4))*2;
            
            deltaNoise = mean(abs(noise).^2); % 噪声功率
            
            noise = noise*sqrt(sig_var/deltaNoise/SNR)/sqrt(2);
            sig_var = mean(abs(rx_data).^2);
            deltaNoise = mean(abs(noise).^2);
            rx_data_noise = rx_data + noise;
        end
    else % 实验不加噪
        rx_data_noise = rx_data;
    end
    %     deltaNoise_list(frame_idx) = deltaNoise;
    
    % LMMSE
    if flagLMMSE == 1
        algorithm_CE = 'LS';
        [bits_err_lmmse(:,frame_idx),SNR_dB_all(:,frame_idx)] = ...
            QPSK_LMMSE(rx_data_noise, ST_training, iter_num, frame_idx, interleave, msg, deltaNoise, h_L, algorithm_CE, block_symbol_len, xPayload_all, DataConvEncInted, code_gen,codeRate, punc);
                
        %         vn_all = abs(xPayload_all).^2;
        %         [bits_err_lmmse(:,frame_idx)] = ...
        %             QPSK_LMMSE_GST(rx_data_noise, ST_training, iter_num, frame_idx, interleave, msg, deltaNoise, h_L, algorithm_CE, 1024, vn_all);
    end
    
    % LMMSE(QPSK_LMMSE2在QPSK_LMMSE的基础上改成动态修改deltaNoise,性能好像差不多)
    if flagLMMSE2 == 1        
        algorithm_CE = 'LS';
        [bits_err_lmmse2(:,frame_idx)] = ...
            QPSK_LMMSE2(rx_data_noise, ST_training, iter_num, frame_idx, interleave, msg, deltaNoise, h_L, algorithm_CE, block_symbol_len, xPayload_all, DataConvEncInted, code_gen);
    end
    
    if flagLMMSE_TDM == 1
       
        algorithm_CE = 'LS';
        [bits_err_lmmse_tdm(:,frame_idx)] = ...
            QPSK_LMMSE_TDM(rx_data_noise, ST_training, iter_num, frame_idx, interleave, msg, deltaNoise, h_L, algorithm_CE, data_symbol_len, xPayload_all, DataConvEncInted, code_gen, data_symbol_len);
        
    end
    
    
    
end

% mse_xhat1 = reshape(mse_xhat1.',(iter_num+1)*frame_num,1);
% exit_e2 = reshape(exit_e2.',(iter_num+1)*frame_num,1);
% P= polyfit(mse_xhat1, exit_e2, 1)
% xi=0:.2:1;  
% yi= polyval(P, xi);  %求对应y值
% figure;plot(xi,yi,mse_xhat1,exit_e2,'r*')

% % figure();
% t=0:1:iter_num;
% legendStr = {};
% % 误码率图
% if flagYang == 1
%     err_rate_bce_ave = sum(bits_err_yang, 2)/(frame_num*tx_num*block_bit_len*block_num);
%     semilogy(t,err_rate_bce_ave,'marker','o','linewidth',1.5);grid on;hold on;
%     legendStr{end+1}='2021 JOE yang';
% end
% if flagLMMSE_TDM == 1
%     err_rate_bce_lmmmse_tdm = sum(bits_err_lmmse_tdm, 2)/(frame_num*tx_num*block_bit_len*block_num);
%     semilogy(t,err_rate_bce_lmmmse_tdm,'marker','o','linewidth',1.5);grid on;hold on;
%     legendStr{end+1}='lmmse TDM';
% end
if flagLMMSE == 1
    err_rate_bce_lmmmse = sum(bits_err_lmmse, 2)/(frame_num*tx_num*block_bit_len*block_num);
%     semilogy(t,err_rate_bce_lmmmse,'marker','o','linewidth',1.5);grid on;hold on;
%     legendStr{end+1}='lmmse';
end
% if flagLMMSE2 == 1
%     err_rate_bce_lmmmse2 = sum(bits_err_lmmse2, 2)/(frame_num*tx_num*block_bit_len*block_num);
%     semilogy(t,err_rate_bce_lmmmse2,'marker','o','linewidth',1.5);grid on;hold on;
%     legendStr{end+1}='lmmse2';
% end

err_mat_all(:,ST_power_idx) = err_rate_bce_lmmmse;

% xlabel('Iteration Number');ylabel('BER');
% legend(legendStr);
% axis([0,iter_num,10e-6,1]);hold on;
% pause(0.1);
end


figure();
semilogy(ST_power_list,err_mat_all(1,:),'linewidth',1.5);hold on;grid on;
semilogy(ST_power_list,err_mat_all(end,:),'linewidth',1.5);hold on;grid on;
xlabel('\beta');ylabel('BER');
title(['SNR=',num2str(SNRdB),'dB,block len=',num2str(block_symbol_len),',code rate=',num2str(codeRate)]);
