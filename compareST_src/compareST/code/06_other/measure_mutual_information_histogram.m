% Measure the mutual information of some LLRs using the histogram method
% Copyright (C) 2008  Robert G. Maunder
% Eq.(19) in reference [4]
% version 2.0, reduce the operation time to 1/6 of that of version 1.0

function mutual_information = measure_mutual_information_histogram(llrs, bits)
% llrs 似然比ln(P0/P1)或者ln(P1/P0)应该都可以 (0对应1,1对应-1)
% bits 原始比特
    if(length(llrs) ~= length(bits))
        error('Must have same number of llrs and bits!');
    end
    
	bit_1_count = sum(bits);
	bit_0_count = length(bits) - bit_1_count;		
    
    % 为什么全0或全1就认为互信息为0？
	if(bit_0_count == 0 || bit_1_count == 0)    % all 0s or all 1s    
        mutual_information = 0.0;      
    else
        % 
        llr_0_noninf = llrs(llrs~=-Inf & llrs~=Inf & bits==0);
        llr_1_noninf = llrs(llrs~=-Inf & llrs~=Inf & bits==1);
    	llr_0_noninfinite_count = length(llr_0_noninf);
    	llr_1_noninfinite_count = length(llr_1_noninf);
    	llr_0_max = max(llr_0_noninf);
    	llr_0_min = min(llr_0_noninf);
    	llr_1_max = max(llr_1_noninf);
    	llr_1_min = min(llr_1_noninf);	
        
        % llr_0 and llr_1 have overlapping data
        % 这个判断:llr_0_min <= llr_1_max && llr_1_min <= llr_0_max
        % 可能是为使得输入为P0/P1或P1/P0都可以
        if(llr_0_noninfinite_count > 0 && llr_1_noninfinite_count > 0 ...
                && llr_0_min <= llr_1_max && llr_1_min <= llr_0_max)           					
    		llr_0_variance = var(llr_0_noninf,1);
    		llr_1_variance = var(llr_1_noninf,1);		
            % 分宽
            bin_width = 0.5*(3.49*sqrt(llr_0_variance)*(llr_0_noninfinite_count^(-1.0/3.0))...
                           + 3.49*sqrt(llr_1_variance)*(llr_1_noninfinite_count^(-1.0/3.0)));	            
            % first bin for -Inf, last bin for +Inf
            if(bin_width > 0.0)
            	bin_offset = floor(min(llr_0_min, llr_1_min)/bin_width)-1; % 组偏移,为了使得分组从0开始
                temp = max(llr_0_max, llr_1_max)/bin_width-bin_offset+1;
            	bin_count = ceil(temp); % 分组数
                if(bin_count == temp)
                    bin_count = bin_count+1;
                end	
            else    % bin_width <= 0 即输入似然比都是0		
        		bin_offset = -1; 
        		bin_count = 3;  
            end
            % 若lots_of_bins = true,则可能:存在多个分组;只有三个分组(bin_count = 3)
            lots_of_bins = true; 
        else    % 3 bins for 0 and 1 without overlapping data 
            % 输入似然比都是Inf,或者0和1对应的似然比恰好可以"分开":
            % llr_0_min <= llr_1_max && llr_1_min <= llr_0_max,这时bin_count = 4
            lots_of_bins = false;
        	bin_count = 4;	
        end
	
        histogram = zeros(2,bin_count);
        % 左右边上是无穷的值(可信度高的区域:0的右边,1的左边)
        histogram(1,[1 bin_count]) = [sum(llrs==-Inf & bits==0) sum(llrs==Inf & bits==0)]; 
        histogram(2,[1 bin_count]) = [sum(llrs==-Inf & bits==1) sum(llrs==Inf & bits==1)];
        if(lots_of_bins == true)
            if(bin_width > 0.0) % 组宽不为0,需要分组(输入似然比不为0)
                % idx range [2 bin_count-1]
                idx_0 = floor(llr_0_noninf/bin_width)-bin_offset+1; % 原始似然比映射到1:bin_count
                idx_1 = floor(llr_1_noninf/bin_width)-bin_offset+1;            
                histogram(1,:) = hist(idx_0,1:bin_count); % 绘制直方图
                histogram(2,:) = hist(idx_1,1:bin_count);                
            else    % 3 bins for 0 and 1 with overlapping data % 组宽为0,不需要分组(相当于输入似然比为0)
                histogram(1:2,2) = [llr_0_noninfinite_count;llr_1_noninfinite_count]; % 两个概率在同一个位置上,最终得到的互信息为0
            end
        else        % 3 bins for 0 and 1 without overlapping data
            histogram(1,2) = llr_0_noninfinite_count; % 这里是为什么这样赋值？应该只是为了使得两个概率"岔开",否则会得到互信息为0
            histogram(2,3) = llr_1_noninfinite_count;
        end
        
        pdf = zeros(2,bin_count); % 第一行为假设x为0的概率密度,第二行为假设x为1的概率密度,
    	pdf(1,:) = histogram(1,:)/bit_0_count; % 直方图归一化,得到概率密度函数
    	pdf(2,:) = histogram(2,:)/bit_1_count;	
        idx_0 = pdf(1,:)>0.0;     % in case of log(0) which will creat NAN
        idx_1 = pdf(2,:)>0.0;
        % 已知概率密度函数(histogram的近似),用"EXIT图在迭代过程分析中的应用"中式10来算互信息
        % 这里只需要根据idx_0/idx_1来取值,如果pdf的值不在idx_0/idx_1的索引上,则下面式子的概率一定为0
    	mutual_information = 0.5*pdf(1,idx_0)*log2(2.0*pdf(1,idx_0)./(pdf(1,idx_0)+pdf(2,idx_0)))'...
                            +0.5*pdf(2,idx_1)*log2(2.0*pdf(2,idx_1)./(pdf(1,idx_1)+pdf(2,idx_1)))';       
        
        
%         myXlabel = 1:bin_count;
%         myXlabel = (myXlabel+bin_offset)*bin_width;
%         figure();
%         plot(myXlabel,pdf(1,:));
%         figure()
%         plot(myXlabel,pdf(2,:));
        
    
    end
end
