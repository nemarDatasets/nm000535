function [sampidx]= sham_match_probabilities(all_erpangles, all_restangles, numctrs, numbins)

sampidx={}; bigctrs=[0:(2*pi/numctrs):(2*pi)-(2*pi/numctrs)];
for ch=1:length(all_erpangles)
    erpangles=all_erpangles{ch}; restangles=all_restangles{ch};
    sampidx{ch}=[];
    for matchreg=1:numctrs
        startreg=((matchreg-1)*(2*pi/numctrs))-(pi/numctrs); endreg=((matchreg-1)*(2*pi/numctrs))+(pi/numctrs);
        ctrs= linspace(startreg,endreg,numbins);
        currpdf=zeros(1,length(ctrs));
        
        sorted_resterpsidx={}; sorted_resterps={};
        for c=1:length(ctrs), sorted_resterps{c}=[]; sorted_resterpsidx{c}=[]; end
    
        eidx=[]; ridx=[];
        for i=1:length(erpangles)
            if isempty(erpangles{i}), continue; end
            dists=circ_dist(erpangles{i}, bigctrs); [~,sortidx]=min(abs(dists));
            if sortidx==matchreg, eidx(end+1)=i; end
        end
        for i=1:length(restangles)
            if isempty(restangles{i}), continue; end
            dists=circ_dist(restangles{i}, bigctrs); [~,sortidx]=min(abs(dists));
            if sortidx==matchreg, ridx(end+1)=i; end
        end
        
        if ~isempty(eidx)
            for i=1:length(eidx)   %create pdf for stim angles
                dists=circ_dist(erpangles{eidx(i)},ctrs); [~,sortidx]=min(abs(dists));
                currpdf(sortidx)=currpdf(sortidx)+1;
            end; currpdf=currpdf./length(eidx);
        else
            currpdf=ones(1,length(ctrs))./length(ctrs);
        end
        
        for i=1:length(ridx)
            dists=circ_dist(restangles{ridx(i)},ctrs); [~,sortidx]=min(abs(dists));
            sorted_resterpsidx{sortidx}(:,end+1)=ridx(i);
        end
        
        currweights=[];
        for c=1:length(ctrs)
            tmp=length(sorted_resterpsidx{c});
            for i=1:length(sorted_resterpsidx{c})
                if currpdf(c) == 0, currweights(sorted_resterpsidx{c}(i))=0;
                else, currweights(sorted_resterpsidx{c}(i))=currpdf(c)/tmp;
                end
            end
        end

        p=[1:length(currweights)];
        tmp=randsample(p,length(ridx),true,currweights);
        sampidx{ch}=[sampidx{ch} tmp];
    end
end
end