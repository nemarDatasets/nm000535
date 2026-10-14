function [alldata] = updateForPhaseOffset(alldata, offset)
%%
for type=1:3
    updated_erpangles={ }; updated_restangles={};
    switch type
        case 1, currerpangles = alldata.erpangles; currrestangles = alldata.restangles;
        case 2, currerpangles = alldata.controlerpangles{1}; currrestangles = alldata.controlrestangles{1};
        case 3, currerpangles = alldata.controlerpangles{2}; currrestangles = alldata.controlrestangles{2};
    end
    
    for elec = 1:length(currerpangles)
        elecerpangles = currerpangles{elec};
        elecrestangles = currrestangles{elec};
        coffset= offset{type}(elec);
        for j=1:length(elecerpangles)
            if ~isempty(elecerpangles{j})
                updated_erpangles{elec}{j} = elecerpangles{j}-coffset;
            else
                updated_erpangles{elec}{j}=[];
            end
        end
        
       for j=1:length(elecrestangles)
            if ~isempty(elecrestangles{j})
                updated_restangles{elec}{j} = elecrestangles{j}-coffset;
            else
                updated_restangles{elec}{j}=[];
            end
        end
    end
    
    switch type
        case 1, alldata.erpangles=updated_erpangles; alldata.restangles=updated_restangles;
        case 2, alldata.controlerpangles{1}=updated_erpangles;alldata.controlrestangles{1}=updated_restangles;
        case 3, alldata.controlerpangles{2}=updated_erpangles;alldata.controlrestangles{2}=updated_restangles;
    end
end

disp('Phase sorting...');
ctrs=[0 pi/2 pi 3*pi/2];
for type=1:3
    clearvars -except alldata ctrs type
    switch type
        case 1 
            chans=alldata.elecs; angs=alldata.erpangles;
            restangs=alldata.restangles; derps= alldata.erps; drest=alldata.resterps;
        case 2
            chans=alldata.controlelecs{1}; angs=alldata.controlerpangles{1};
            restangs=alldata.controlrestangles{1}; derps= alldata.controlerps{1}; drest=alldata.controlresterps{1};
        case 3
             chans=alldata.controlelecs{2}; angs=alldata.controlerpangles{2};
            restangs=alldata.controlrestangles{2}; derps= alldata.controlerps{2}; drest=alldata.controlresterps{2};
    end
    tmprest_sorted={}; tmperps_sorted={};
    for i=1:length(ctrs)
        for ch=1:length(chans)
            tmpangs_sorted{i,ch}=[];tmperps_sorted{ch,i}=[]; tmprest_sorted{ch,i}=[];
        end
    end
    
    for ch=1:length(chans)
        cr=angs{ch};
        for i=1:length(cr)
            if isempty(cr{i}), continue; end
            dists=circ_dist(cr{i},ctrs);
            [~,sortidx]=min(abs(dists));
            tmperps_sorted{ch, sortidx}(:,end+1)= derps{ch}{i};
        end
    end
    
    for ch=1:length(chans)
       cr=restangs{ch};
        for i=1:length(cr)
            if isempty(cr{i}), continue; end
            dists=circ_dist(cr{i},ctrs);
            [~,sortidx]=min(abs(dists));
            tmprest_sorted{ch, sortidx}(:,end+1)= drest{ch}{i};
        end
    end
    
    for ch=1:length(chans)
        for n=1:4
            tmpmeanerp_sorted{ch,n}=mean(tmperps_sorted{ch,n},2);
            tmpmeanrest_sorted{ch,n}=mean(tmprest_sorted{ch,n},2);
        end
    end
    
    switch type
        case 1
           alldata.rest_sorted=tmprest_sorted;  alldata.erps_sorted=tmperps_sorted;
           alldata.mean_erps_sorted=tmpmeanerp_sorted;
           alldata.mean_rest_sorted=tmpmeanrest_sorted;
        otherwise
           alldata.controlrest_sorted{type-1}=tmprest_sorted; alldata.controlerps_sorted{type-1}=tmperps_sorted;
           alldata.controlmean_erps_sorted{type-1}=tmpmeanerp_sorted;
              alldata.controlmean_rest_sorted{type-1}=tmpmeanrest_sorted;
    end
end
end