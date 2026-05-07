% Measure the mutual information of some LLRs using the averaging method
% Copyright (C) 2008  Robert G. Maunder
% Equation under Fig4 in reference [3]

function mutual_information = measure_mutual_information_averaging(llrs)
    P0 = exp(llrs)./(1+exp(llrs));  % NAN may be created by operation on inf or div/rem on zero
   	P0 = P0(P0>0.0 & P0<1.0);       % pick out the 0s and 1s
    P1 = 1-P0;
    % 等价于"EXIT图在迭代过程分析中的应用"中式19
    entropies = -P0.*log2(P0)-P1.*log2(P1); % such as log2(0) = NAN 
    if length(entropies)==0
        mutual_information = 1;
    else
        mutual_information = 1-sum(entropies(~isnan(entropies)))/length(entropies); % pick out the non-NANs
    end
end
