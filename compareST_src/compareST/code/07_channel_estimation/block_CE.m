function [Hbmp, covar_list] =  block_CE(yBmp,Diction,h_L,range_CE,algorithm_CE, sigma)


range_CE_len = size(range_CE,1); % 
ch_num = size(yBmp,2);
Hbmp = zeros(h_L, range_CE_len, ch_num);
covar_list = cell(range_CE_len,ch_num);
for  range_CE_idx = 1:range_CE_len
    start_idx = range_CE(range_CE_idx,1);
    end_idx = range_CE(range_CE_idx,2);
    Df = Diction(start_idx:end_idx,:); 
    for ch_idx=1:ch_num
        y_data = yBmp(start_idx:end_idx,ch_idx);        
        [Hbmp(:, range_CE_idx, ch_idx), covar_list{range_CE_idx,ch_idx}]= CE_choose(y_data, Df, algorithm_CE, [], sigma);
%         figure();plot(abs(Hbmp(:, range_CE_idx, ch_idx)));
        covar_list{range_CE_idx,ch_idx} = covar_list{range_CE_idx,ch_idx};
    end

end