load('example_channel.mat', 'hmat', 'dt', 'df')
B=10e3; % bandwidth [Hz]

% df: freq. res. M=B/df+1;
% dt: time resolution (s), N = T_tot/dt;
% Delay res. = 1/B (s);

[M,N] = size(hmat);
delay = 1000*[0:M-1]/B; %ms
time = [0:N-1]*dt;

%% 2D LTV CIR
figure;image(delay, time, abs(hmat).',  'CDataMapping','scaled');
xlabel('Delay (ms)'); ylabel('Time (s)'); 
colorbar;

%% 3D LTV CIR 
figure; surf(time,delay, abs(hmat));
xlabel('Time (s)'); ylabel('Delay (ms)'); 

%% Channel Gain along Time since Tx is moving
PowerTV = mean(abs(hmat).^2);
figure; plot(time,PowerTV);xlabel('Time (s)'); 

%% Power Delay Profile, Nonsence since the cir is time=varying
PowerDL = mean(abs(hmat).^2,2);
figure; plot(delay,PowerDL);xlabel('Delay (ms)');

%% Chanel Impulse Response at one time
figure;plot(delay, abs(hmat(:,10))); 
xlabel('Delay (ms)');

%% Chanel Frequency Response at one time
fvtool(hmat(:,10));


%% Channel Time-Varying of one (strong in average) path 
[~,idxStrongPath] = max(PowerDL);
figure; subplot(2,1,1);plot(time,real(hmat(idxStrongPath,:)));
xlabel('Time (s)'); ylabel('Real part Amplitude'); % in time domain
subplot(2,1,2);plot(time,imag(hmat(idxStrongPath,:)));
xlabel('Time (s)'); ylabel('Imaginary part Amplitude'); % in time domain
fvtool(hmat(idxStrongPath,:));         % in frequency domain, i.e, Doppler

%% The Doppler Spreading of all the multipaths
Doppler0 = abs(fft(hmat,[],2)).^2;
Doppler = fftshift(sum(Doppler0,1));
figure;semilogy(([0:N-1]/N-1/2)*B,Doppler);
%得到负向Doppler Spreading Spectrum，与收发背向使离比较吻合，但是范围在-400到-200Hz的范围
%与 fmax = v*fc/c = 5*10e3/1.5e3=33Hz相关太大，
% 可以通过测试一个带通信号或基带信号的输出信号的频谱来判断Doppler扩展的大小
figure;semilogy(([0:N-1]/N-1/2)*B,Doppler0(idxStrongPath,:));

%Interpreting in the time dimension, since time res. is far larger than delay res.

