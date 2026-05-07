function [ deinterleaved ] = deint1000(interleaved,inter_pos)
    L=length(inter_pos);
    deinterleaved=zeros(L,1);
    for i=1:L
        deinterleaved(inter_pos(i))=interleaved(i);
    end
end

