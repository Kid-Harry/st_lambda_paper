function [dec] = convert2dec( bin )

dec=zeros(length(bin)/2,1);
 for i=1:length(bin)/2
     dec(i)=bin2dec(num2str(bin((2*i):-1:2*i-1)));%转化为十进制
     %dec(i)=bin2dec(num2str(bin((2*i-1):2*i)));%转化为十进制
 end
end