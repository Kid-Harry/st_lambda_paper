function mycolor = mycolor(ind)
%MYCOLOR Get the color vector.
%
%Example:
%   mycolor(5)  
%   mycolor(1:14)

%   Copyright 2013 by Shefeng Yan
%   Institute of Acoustics, Chinese Academy of Sciences
%   $MATLAB Version: 8.0.0.783 (R2012b) $
%   $Date: 2013/10/27 11:27:31 $

%allcolorvec= [0 0 1;0 0.75 0;1 0 0;0 0.75 0.75;1 0 1;0.75 0.75 0;0 0   0];
allcolorvec = [0 0 0;0 0    1;1 0 0;0 0.75 0   ;1 0 1;0 0.75 0.75;1 0.5 0;0.5 0.5 0.5];
mycolor = allcolorvec(mod(ind-1,8)+1,:);