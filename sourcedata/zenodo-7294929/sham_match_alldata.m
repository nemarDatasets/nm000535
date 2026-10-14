function [alldata] = sham_match_alldata(alldata)
disp('Phase-matching the stimulation-free trials...');
ctrs=4; numbins=15;
for type=1:(1+length(alldata.controlelecs))
    switch type
        case 1
            currchans=alldata.elecs; restangles=alldata.restangles; 
            erpangles=alldata.erpangles; resterps=alldata.resterps;
        otherwise
            currchans=alldata.controlelecs{type-1}; restangles=alldata.controlrestangles{type-1};
            erpangles=alldata.controlerpangles{type-1}; resterps=alldata.controlresterps{type-1};
    end
    
    matchidx=sham_match_probabilities(erpangles, restangles, ctrs, numbins);
    tmprestangles={}; tmpresterps={};
    for ch=1:length(currchans)
        tmp = restangles{ch}; tmprestangles{ch}=tmp(matchidx{ch});
        tmp= resterps{ch}; tmpresterps{ch}=tmp(matchidx{ch});
    end
    
    %sort
    sortctrs=[0 pi/2 pi 3*pi/2];
    tmprest_sorted={}; for i=1:length(sortctrs), for ch=1:length(currchans),tmprest_sorted{ch,i}=[]; end; end
  
    for ch=1:length(currchans)
        cr=tmprestangles{ch};
        for i=1:length(cr)
            dists=circ_dist(cr{i},sortctrs); [~,sortidx]=min(abs(dists)); 
            tmprest_sorted{ch, sortidx}(:,end+1)=tmpresterps{ch}{i};
        end
    end
    
    switch type
        case 1, alldata.rest_sorted=tmprest_sorted; alldata.resterps=tmpresterps; alldata.restangles=tmprestangles;
        otherwise, alldata.controlrest_sorted{type-1}=tmprest_sorted;  alldata.controlresterps{type-1}=tmpresterps; alldata.controlrestangles{type-1}=tmprestangles;
    end
end
end