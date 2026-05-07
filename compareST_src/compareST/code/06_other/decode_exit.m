function exit_d_estimate = decode_exit(exit_e_estimate, codeRate)

    % 需要先得到译码器的EXIT曲线
    file_name_exit = ['./para/EXIT_code',num2str(codeRate),'.mat'];
    if exist(file_name_exit)
        load(file_name_exit);
    end
    
%     % 多项式拟合
%     x = requested_IA; % 输入先验信息
%     y = exit_e; % 译码相应输出
%     p = polyfit(x,y,4); % 多项式拟合
%     exit_d_estimate1 = polyval(p,exit_e_estimate); % 根据拟合的多项式得到输出外信息

    % 直接平滑
    requested_IA = [requested_IA;1];
    exit_e = [exit_e;1];
    min_IA = requested_IA(requested_IA<exit_e_estimate);
    min_IA = min_IA(end);
    min_IA_idx = find(requested_IA==min_IA);    
    max_IA = requested_IA(requested_IA>exit_e_estimate);
    max_IA = max_IA(1);
    max_IA_idx = find(requested_IA==max_IA);
%     exit_d_estimate2 = (exit_e(min_IA_idx) + exit_e(max_IA_idx))/2;
    exit_d_estimate = exit_e(min_IA_idx) + (exit_e(max_IA_idx) - exit_e(min_IA_idx))*(exit_e_estimate-min_IA)/(max_IA-min_IA);
    
end