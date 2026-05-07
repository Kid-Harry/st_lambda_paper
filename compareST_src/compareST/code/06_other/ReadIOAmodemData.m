function data = ReadIOAmodemData(filename)
%% 读声学所节点采集的数据，4个通道的采样数据，每一列分别为一个通道
% filename: 文件名，可以包括路径
% Fs: 采样率，用显示频谱图
%     disp('Begin to read data files...');
    fid = fopen(filename);  %此处填写文件名
    fseek(fid, 1024, 0);    %跳过前1024B文件头信息
    data0 = fread(fid,'int16');
    fclose(fid);
%     disp('End of reading.');
%     disp('Begin to transform data format...');
    step =10;
    nBlocks = length(data0)/512/4;
    for n=1:nBlocks       %通道分离
        for k=1:4
            data(k,512*(n-1)+[1:512]) = data0((n-1)*512*4+512*(k-1)+[1:512]);
        end
        if round(100*n/nBlocks) >= step
%             disp(['Transforming completed ',num2str(step),'%.']);
            step = step + 10;%每完成10%显示1次。
        end
%         data(1,512*(n-1)+1:512*(n-1)+512) = data0((n-1)*512*4+1:(n-1)*512*4+512);
%         data(2,512*(n-1)+1:512*(n-1)+512) = data0((n-1)*512*4+512+1:(n-1)*512*4+512+512);
%         data(3,512*(n-1)+1:512*(n-1)+512) = data0((n-1)*512*4+512*2+1:(n-1)*512*4+512*2+512);
%         data(4,512*(n-1)+1:512*(n-1)+512) = data0((n-1)*512*4+512*3+1:(n-1)*512*4+512*3+512);
    end
%     data = data'/32768;  %data矩阵中存放的即为4个通道的采样数据，每一列分别为一个通道
%     if (ShowTFfig==1)
%         for k=1:1
%             figure;subplot(211); plot([0:size(data,1)-1]/Fs,data(:,k));  title(['ch',num2str(k)]);
%             subplot(212);specgram(data(:,k), 1024, Fs, [], []);title('Spectrum of Tx');
%         end
%     end
end