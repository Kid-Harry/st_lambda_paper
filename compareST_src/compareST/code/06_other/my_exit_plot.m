function my_exit_plot(MID,MIE, iter_num)
%     % 画译码轨线
%     MIE=zeros(1,iter_num);      % mutual information of equalizer output LLRs
%     MID=zeros(1,iter_num);      % mutual information of decoder output LLRs
%     for it=1:iter_num
%         if ut_sample2mi(Le_exit(:,it))==0
%             break;
%         end
%         MIE(it:end)=ut_sample2mi(Le_exit(:,it));
%         MID(it:end)=ut_sample2mi(Lin_exit(:,it));
%     end
    % 均衡器输出互信息
    me=[]; md=0;
    for n=1:iter_num
        me=[me MIE(n) MIE(n)];
    end
    % 译码器输出互信息
    for n=1:iter_num
        md=[md MID(n) MID(n)];
    end
    md=[0 md];
    me=[0 me MIE(iter_num)];
    equ_line(1,:)=md;
    equ_line(2,:)=me;

    load('./para/Conv_bound_[H_[7 5]]_[Iter_5]_[Nf_1000].mat');
    dec_line(1,:)=Tout;
    dec_line(2,:)=Tin;

    % EXIT plot
    EXIT_plot(equ_line,dec_line);

end


function EXIT_plot(equ_line,dec_line)

md=equ_line(1,:);
me=equ_line(2,:);

Tout=dec_line(1,:);
Tin =dec_line(2,:);

myfigure;
plot(md,me,'marker','square','color','blue','linestyle','-','markerfacecolor','blue');hold on;
plot(Tout,Tin,'--','color','black');

legend('equalizer','BCJR decoder','location','southeast');
axis([0 1 0 1]);
xlabel('$${I}^{\rm{E}}_{\rm{i}}=I^{\rm{D}}_{\rm{o}}$$','interpreter','latex');
ylabel('$$I^{\rm{E}}_{\rm{o}}=I^{\rm{D}}_{\rm{i}}$$','interpreter','latex');

end