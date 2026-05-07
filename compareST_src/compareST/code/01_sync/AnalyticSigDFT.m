function [asig_DFT_conj,asig_pwr] = AnalyticSigDFT(sig, len)
    asig_DFT = fft(sig,2*len); %a代表解析analytic
    asig_DFT([len+1:end])=[];%负频率清零，得到解析信号
    asig_DFT_conj = conj(asig_DFT);
    asig_pwr = asig_DFT.'*asig_DFT_conj;
end