function [ interleaved ] = int1000(codedbits,inter_pos)
    L=length(inter_pos);
    interleaved=zeros(L,1);
    for i=1:L
        interleaved(i)=codedbits(inter_pos(i));
    end
end

