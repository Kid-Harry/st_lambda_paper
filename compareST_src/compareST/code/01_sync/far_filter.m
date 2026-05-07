function out=far_filter(in,doppler_factor,farrow_filter,m,n,len,frame_len)
for i=1:m
    f(i,:)=conv(farrow_filter(i,:),in);
end
sample_interval=1+doppler_factor;
for i=0:frame_len-1
    time=i*sample_interval;
    pos=floor(time);
    delta=time-pos;
    if(pos>=0 && pos<frame_len)
        out(i+1)=f(m,pos+1+len);
        for j=m-1:-1:1
            out(i+1)=out(i+1)*delta+f(j,pos+1+len);
        end
    else
        out(i+1)=0;
    end
end
end