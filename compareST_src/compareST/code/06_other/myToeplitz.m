function[toeplitzMax] = myToeplitz( col,row)
% 实现MIMO的信道toeplitz矩阵

step = size(row,1);
toeplitzMax = zeros(size(col,1),size(row,2));

count = 1;
for idx = 1:step:size(col,1)
    
    toeplitzMax(idx:idx+step-1,count:end) = row(:,1:end-count+1);
    count = count + 1;
    
end
