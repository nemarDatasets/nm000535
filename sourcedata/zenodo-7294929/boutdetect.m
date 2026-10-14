function [pbouts] = boutdetect(alldata)
freqs = logspace(log10(1), log10(60), 50); sr=1000;
thetaidx=find(freqs>=3,1):find(freqs<=8, 1, 'last');
meanpow=[]; pbouts=[];
for e=1:length(alldata.restrec{1})
    [B,~,F]=BOSC_tf(alldata.restrec{1}{e}, freqs, sr, 6);
    B=B+(1e-25);
    [pv, meanpower]=BOSC_bgfit(freqs,B);
    [powthresh,durthresh]=BOSC_thresholds(sr,.95,3,freqs,meanpower);
    
    meanpow(end+1)=mean(mean(B(thetaidx,:)));
    
    overalldetected=zeros(1,length(alldata.restrec{1}{e}));
    for fr=thetaidx
        detected=BOSC_detect(B(fr,:), powthresh(fr), durthresh(fr), sr);
        overalldetected=overalldetected+detected;
    end
    pbouts(end+1)=length(find(overalldetected))/length(overalldetected);
end
end