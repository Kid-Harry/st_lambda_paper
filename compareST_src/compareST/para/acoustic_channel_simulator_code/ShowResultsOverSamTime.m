% 改为生成69个帧的仿真信道 2022.5.22kun


load('example_channel.mat', 'hmat', 'dt', 'df')
B=10e3; % bandwidth [Hz]

% df: freq. res. M=B/df+1;
% dt: time resolution (s), N = T_tot/dt;
% Delay res. = 1/B (s);

%% 时间轴过采样

frame_num = 69; % 69个帧的数据

% hmat=hmat(:,800:831);%N偶数  设置32个点

tic

hmat_tmp=hmat(1:120,800:807);%N偶数  设置32*16个点
OverSamRate=500;
[M,N] = size(hmat_tmp);
M1=N*(OverSamRate+1);
hmatOSamT=zeros(M,M1,frame_num);
hmatOSamT_cut=zeros(M,2600,frame_num);

for frame_idx = 1:frame_num
    frame_idx
    hmat_tmp=hmat(1:120,(800:807)+(frame_idx-1)*8);
    [M,N] = size(hmat_tmp);
    OverSamRate=500;
    M1=N*(OverSamRate+1);
    delay = 1000*[0:M-1]/B; %ms

    % resT=dt/
    time = [0:M1-1]/B; %dt=0.05, 500倍过采样  time = [0:N-1]*dt

    FFT_hmatOSamT=zeros(M,N);
    for i=1:M
        FFT_hmatOSamT(i,:)=fft(hmat_tmp(i,:));
        hmatOSamT(i,:,frame_idx)=[FFT_hmatOSamT(i,1:end/2),zeros(1,N*OverSamRate),FFT_hmatOSamT(i,end/2+1:end)];
        hmatOSamT(i,:,frame_idx)=ifft(hmatOSamT(i,:,frame_idx)); 
        hmatOSamT_cut(i,:,frame_idx) = hmatOSamT(i,1:2600,frame_idx);
    end
end
toc

% hmatOSamT_For_Syn=hmatOSamT(1:256,2500:3779);%16000:16639   2500:3139  1:128  1:96
% file_name='hmatOSamT_For_Syn';
% save([file_name, '.mat'],'hmatOSamT_For_Syn');
% load('hmatOSamT_For_Syn.mat','hmatOSamT_For_Syn');
% figure;image(delay,time,abs(hmatOSamT_For_Syn).',  'CDataMapping','scaled');
% xlabel('Delay (ms1)'); ylabel('Time (s1)'); 
% colorbar;


%% 2D LTV CIR
figure;image(delay,time,abs(hmatOSamT_cut(:,:,2)).',  'CDataMapping','scaled');
xlabel('Delay (ms)'); ylabel('Time (s)'); 
colorbar;

% %% 3D LTV CIR 
% % figure; surf(time,delay, abs(hmatOSamT));
% % xlabel('Time (s)'); ylabel('Delay (ms)'); 
% 
% %% Channel Gain along Time since Tx is moving
% PowerTV = mean(abs(hmatOSamT).^2);
% figure; plot(time,PowerTV);xlabel('Time (s)'); 
% 
% %% Power Delay Profile, Nonsence since the cir is time=varying
% PowerDL = mean(abs(hmatOSamT).^2,2);
% figure; plot(delay,PowerDL);xlabel('Delay (ms)');
% 
% %% Chanel Impulse Response at one time
% figure;plot(delay, abs(hmatOSamT(:,10))); 
% xlabel('Delay (ms)');
% 
% %% Chanel Frequency Response at one time
% fvtool(hmatOSamT(:,10));
% 
% 
% %% Channel Time-Varying of one (strong in average) path 
% [~,idxStrongPath] = max(PowerDL);
% figure; subplot(2,1,1);plot(time,real(hmatOSamT(idxStrongPath,:)));
% xlabel('Time (s)'); ylabel('Real part Amplitude'); % in time domain
% subplot(2,1,2);plot(time,imag(hmatOSamT(idxStrongPath,:)));
% xlabel('Time (s)'); ylabel('Imaginary part Amplitude'); % in time domain
% fvtool(hmatOSamT(idxStrongPath,:));         % in frequency domain, i.e, Doppler
% 
% %% The Doppler Spreading of all the multipaths
% Doppler0 = abs(fft(hmatOSamT,[],2)).^2;
% Doppler = fftshift(sum(Doppler0,1));
% figure;semilogy(([0:M1-1]/M1-1/2)*B,Doppler);
% %得到负向Doppler Spreading Spectrum，与收发背向使离比较吻合，但是范围在-400到-200Hz的范围
% %与 fmax = v*fc/c = 5*10e3/1.5e3=33Hz相关太大，
% % 可以通过测试一个带通信号或基带信号的输出信号的频谱来判断Doppler扩展的大小
% figure;semilogy(([0:M1-1]/M1-1/2)*B,Doppler0(idxStrongPath,:));
% 
% %Interpreting in the time dimension, since time res. is far larger than delay res.




