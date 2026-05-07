function [ s,t ] = hfm( fmin, fmax, N, fs,rof )
%
% generates an HFM pulse (hyperbolic frequency modulation, a.k.a. linear period modulation)
%
% fmin       = min frequency
% fmax       = max frequency
% T          = duration of time-series
% N  = points of sample
% fs = samples per second
% rof = rise (1) or fall(otherwise)

% N      =  round(T * fs);
T = N/fs;
ts = 1/fs;
% time=linspace(T/N,T,N); 
t = linspace( 0.0, T - ts, N ).';

b = ( fmin - fmax )/( fmin * fmax * T );
P1 = 1 / fmin;
 s = cos( ( 2 * pi / b ) * log( 1 + b * t / P1 ) );     %对ideal不合适，但是对信道估计结果适用，为什么？%%为什么压迫多除以P1--byCD？

if (rof~=1) s=flipud(s);end
%s = exp(1i*( ( 2 * pi / b ) * log( 1 + b * time / P1 ) ) ); %对ideal情况适用非常好，为什么？
%in_fre=1/b*(1+b*time/P1).^(-1)*b/P1;
% plot(time, in_fre)
% debug=1;
% figure; subplot(211);plot(t,s);xlim([t(1),t(end)]);subplot(212);specgram( s, 64, fs, [], [] );
