function dest = QSPK_Syn_CD_128k(sigrx,flagFR,minPeak,Fs,nTrainBP, Fc,Fnyq)
% sigrx: 待搜索特定训练序列出现位置的接收信号
% ts_DFT_conj: 训练序列解析信号时域逆序列的2*nTrainBP点DFT，只有非负频率的nTrainBP数
% ts_DFT_pwr:   ts功率之和
% 上面序列及其功率在本函数之外统一计算，不必每次同步单独计算
% nTrainBP: 训练序列长度

flagFigure = 0;

% Fc = 12e3;       % Carrier frequency (Hz)
% Fnyq = 8e3;      % Nyquist Symbol rate;

% 0为降,1为升
if flagFR==0
    HFM_fall = hfm( Fc - Fnyq/2, Fc + Fnyq/2, nTrainBP, Fs ,0)*sqrt(2/5)*5/4;
    [ts_DFT_conj,ts_DFT_pwr] = AnalyticSigDFT(HFM_fall, nTrainBP);
elseif flagFR==1
    HFM_rise = hfm( Fc - Fnyq/2, Fc + Fnyq/2, nTrainBP, Fs ,1)*sqrt(2/5)*5/4;
    [ts_DFT_conj,ts_DFT_pwr] = AnalyticSigDFT(HFM_rise, nTrainBP);
end

dcur = 0;
dest=-1;times=0;
len = length(sigrx);
while (len - dcur >= 2*nTrainBP) 
        times = times + 1;
        rxwin = sigrx(dcur + (1:2*nTrainBP));
        % Cross-Correlation between received sequence and transmitted fall HFM
        rxwin_DFT = fft(rxwin);
        rxwin_DFT = rxwin_DFT((1:nTrainBP));%取非负频率nTrainBP个数
        rho = ifft(ts_DFT_conj .* rxwin_DFT,2*nTrainBP);%频域相乘 2*nTrainBP 点 IFFT, 即时域基带相关 
        rxwin_pwr = rxwin_DFT'*rxwin_DFT;       %接收信号功率之和

        rho = (2*nTrainBP)*rho/sqrt(ts_DFT_pwr*rxwin_pwr);%rho(1);
        %rho = [rho([nTrainBP+1:end]);rho([1:nTrainBP])];
        warning off;
        [pks,locs] = findpeaks(abs(rho),'MINPEAKHEIGHT',minPeak);warning on;
        %跟实部加上虚部提前两位之和，以及 带正负的模比较，还是单纯的模效果最好，
        %此时，相关系数的包络特性比较好，特别容易看出多径的数量
    
        %  rhoboth = real(rho(1:2*nTrainBP-2))+ imag(rho(3:2*nTrainBP));
        % [pks,locs] = findpeaks(abs(rhoboth),'MINPEAKHEIGHT',minPeak);warning on;
        % rhoamp = abs(rho) .* sign(angle(rho));
         if (~isempty(locs)) %findpeaks(rho1)

            [maxpks,idx] = max(pks);
            idx = find(pks(1:idx)>maxpks/2); %向前找到第一条主径，峰值不低于最大峰值一半
            dest =locs(idx(1));
            
            if flagFigure == 1
                figure;subplot(2,1,1); % plot(rxwin);
                offset = 0;
                plot(sigrx(dcur + (1-offset:2*nTrainBP+offset)));
                title('ts rx');xlim([1-offset,2*nTrainBP+offset]);grid on;
                hold on;plot([dest+offset,dest+offset],[1,-1],'ro-');
                subplot(2,1,2);plot(abs(rho));hold on;stem(locs,abs(rho(locs)),'ro-');
                stem(dest,abs(rho(dest)),'k*-');
                xlim([1,2*nTrainBP]);grid on;legend('rho','pks','dest');
            end
            
%             % cd代码
%             if(dest<= nTrainBP+100)%暂时放松100个点吧
%                 % 如果峰值在后一半，则表明最强信号还未能完全到达，需要滑动一个窗口，但此标准在实际中可能有些过于严格，因为多径的存在
%                 dest = dcur +dest;
%                 break;%退出搜索
%             end
            
            % 改成下面 **kun
            dcur = dcur + dest-1200; % 如果超范围了,这个参数可以调小一点
            if dcur<0
                dcur=0;
            end
            rxwin = sigrx(dcur + (1:2*nTrainBP));
            rxwin_DFT = fft(rxwin);
            rxwin_DFT = rxwin_DFT((1:nTrainBP));%取非负频率nTrainBP个数
            rho = ifft(ts_DFT_conj .* rxwin_DFT,2*nTrainBP);%频域相乘 2*nTrainBP 点 IFFT, 即时域基带相关 
            rxwin_pwr = rxwin_DFT'*rxwin_DFT;       %接收信号功率之和
            rho = (2*nTrainBP)*rho/sqrt(ts_DFT_pwr*rxwin_pwr);%rho(1);
            %rho = [rho([nTrainBP+1:end]);rho([1:nTrainBP])];
            warning off;
            [pks,locs] = findpeaks(abs(rho),'MINPEAKHEIGHT',minPeak*0.5);warning on; 
            [maxpks,idx] = max(pks);
            idx = find(pks(1:idx)>maxpks/2); %向前找到第一条主径，峰值不低于最大峰值一半
            dest =locs(idx(1));
            if flagFigure == 1
                figure;subplot(2,1,1); % plot(rxwin);
                offset = 0;
                plot(sigrx(dcur + (1-offset:2*nTrainBP+offset)));
                title('ts rx');xlim([1-offset,2*nTrainBP+offset]);grid on;
                hold on;plot([dest+offset,dest+offset],[1,-1],'ro-');
                subplot(2,1,2);plot(abs(rho));hold on;stem(locs,abs(rho(locs)),'ro-');
                %plot(real(rhoboth));hold on;stem(locs,real(rhoboth(locs)),'ro-');
                %plot([1:2*nTrainBP]-2,imag(rho),'g');hold on;stem(locs,imag(rho(locs)),'ro-');
                stem(dest,abs(rho(dest)),'k*-');
                xlim([1,2*nTrainBP]);grid on;legend('rho','pks','dest');
            end
            dest = dcur +dest;
            break;
               
         end % findpeaks(rho)
         dcur= dcur + nTrainBP;%没有搜到相关值较大的点
end %while





