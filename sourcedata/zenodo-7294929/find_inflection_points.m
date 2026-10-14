function [infl]= find_inflection_points(mean_erps_sorted,time, sr)
%%
exclusionlength= 20; %ms, how many ms to exclude after stim due to artifact
meanerp=zeros(size(mean_erps_sorted{1,1}));tmpsem=[];
for n=1:size(mean_erps_sorted,2)
    meanerp=meanerp+cellmean(mean_erps_sorted(:,n));
    tmpsem(n,:)=var(cell2mat(mean_erps_sorted(:,n)')');
end

%search for negative peaks
meanerp=-1*meanerp./n;
startidx=find(time>=0, 1) + exclusionlength*sr/1000;
[~,locs]=findpeaks(meanerp(startidx:end), 'NPeaks',2, 'MinPeakDistance', 50);
locs=locs+startidx-1

%get all inflection points
checkme=smooth(gradient(meanerp),7);inflstart=[]; inflend=[];
for i=3:length(checkme)-1 
    og=checkme(i-1);
    if og*checkme(i)<=0
        if checkme(i)>og, inflstart(end+1)=i-1; inflend(end+1)=i;end
    end 
end; inflstart=unique(inflstart); inflend=unique(inflend);

infl={};
%identify inflections around peaks
for p=1:length(locs)
    cloc=locs(p); 
    tmp=inflend; tmp(tmp>=cloc)=[];  tmp(meanerp(tmp)> meanerp(cloc)-1)=[];
    if isempty(tmp)
        ccheck=checkme(cloc-150:cloc-10); ccheck(meanerp(cloc-150:cloc-10)>=meanerp(cloc))=[];
        [~,g]=max(ccheck); infl{p}(2)=g+cloc-150+1;
    else, [~,g]=min(abs(tmp-cloc));  infl{p}(1)=tmp(g);
    end
    
    tmp=inflstart;  tmp(meanerp(tmp) >meanerp(cloc)-1)=[];
    tmp(tmp<=cloc)=[]; 
    if isempty(tmp) %if no inflection points after peak
        ccheck=checkme(cloc+10:cloc+150); ccheck(meanerp(cloc+10:cloc+150)>=meanerp(cloc))=[];
        [~,g]=max(ccheck); infl{p}(2)=g+cloc+10-1;
    else, [~,g]=min(abs(tmp-cloc)); infl{p}(2)=tmp(g);
    end
end

%exclude data from before the exclusion timepoint (stim artifact)
for p=1:length(locs), if infl{p}(1)<=startidx, infl{p}(1)=startidx; end; end

meanerp=meanerp*-1; 
tmpsem=sum(tmpsem)*size(mean_erps_sorted,2)/((size(mean_erps_sorted,2)-1)*size(mean_erps_sorted,1));
tmpsem=sqrt(tmpsem)/sqrt(size(mean_erps_sorted,2));


   figure();
   plotComps(meanerp', meanerp', tmpsem, tmpsem, infl);
   semplot(meanerp', tmpsem, time,'r',0);
   % curridx=1:infl{1}(1); semplot(meanerp(curridx)', tmpsem(curridx), time(curridx), 'r',0);
   % curridx=infl{1}(1):infl{1}(2);semplot(meanerp(curridx)', tmpsem(curridx), time(curridx),'b',0);
   % curridx=infl{1}(2):infl{2}(1); semplot(meanerp(curridx)', tmpsem(curridx), time(curridx),'r',0);
   % curridx=infl{2}(1):infl{2}(2); semplot(meanerp(curridx)', tmpsem(curridx), time(curridx),'g',0);
    %curridx=infl{2}(2):1251; semplot(meanerp(curridx)', tmpsem(curridx), time(curridx),'r',0);
    ylim([-50 50]); xlim([-50 500]); axis ij;
    set(gcf,'Position',[100 100 600 300])
    hold on;
    yline(0); box off;
end