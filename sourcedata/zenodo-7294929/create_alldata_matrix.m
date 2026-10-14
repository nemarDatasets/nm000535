function [alldata] = create_alldata_matrix(datadir, reftype)
%%
disp('Creating alldata matrix...');
allfn=dir(datadir);
counter =1; cntrlcounter={};
alldata={}; alldata.subjs={};alldata.controllabels={};
alldata.erps_sorted={}; alldata.rest_sorted={};
alldata.controlerps_sorted={}; alldata.controlrest_sorted={};
alldata.erps={}; alldata.controlerps={};
alldata.resterps={}; alldata.controlresterps={};
alldata.elecs={}; alldata.controlelecs={};
alldata.erpangles={}; alldata.controlerpangles={};
alldata.restangles={}; alldata.controlrestangles={};
alldata.restrec=cell(1,3);
for i=1:length(allfn)
    cn=allfn(i).name;
    if contains(cn, ['output_' reftype '.mat'])
        alldata.subjs{end+1}=cn(1:5); load([datadir '\' cn]); disp([cn]);
        alldata.elecs= [alldata.elecs strcat(cn(1:5), '_', hcchans)];
        alldata.restrec{1}=[alldata.restrec{1} restrec{1}];
        try alldata.restrec{2}= [alldata.restrec{2} restrec{2}]; catch, end
        try alldata.restrec{3}= [alldata.restrec{3} restrec{3}]; catch, end

        for j=1:size(erps_sorted,2)
            alldata.erps{counter}=erps(:,j); alldata.resterps{counter}=rest_erps(:,j);
            alldata.erpangles{counter}=erpangles(j,:);alldata.restangles{counter}=restangles(j,:);
            for n=1:4, alldata.erps_sorted{counter, n}=erps_sorted{n, j}; alldata.rest_sorted{counter, n}=rest_sorted{n, j}; end
            counter = counter+1;
        end
        
        if exist('controlchans', 'var')
            for c=1:length(controllabels)
                [~, idx]=intersect(alldata.controllabels, controllabels{c});
                if isempty(idx)
                    alldata.controllabels{end+1}= controllabels{c}; idx=length(alldata.controllabels);
                    alldata.controlerps{end+1}={}; alldata.controlresterps{end+1}={};
                    alldata.controlrestangles{end+1}={}; alldata.controlerpangles{end+1}={};
                    alldata.controlelecs{end+1}={};
                    alldata.controlerps_sorted{idx}={}; alldata.controlrest_sorted{idx}={};
                    cntrlcounter{idx}=1;
                end
                currchans=controlchans{c};
                for j=1:length(currchans)
                    alldata.controlelecs{idx}{end+1}=strcat(cn(1:5), '_', currchans{j});
                    alldata.controlerps{idx}{end+1}=controlerps{c}(:,j);
                    alldata.controlresterps{idx}{end+1}=controlresterps{c}(:,j);
                    alldata.controlerpangles{idx}{end+1}=controlerpangles{c}(j,:);
                    alldata.controlrestangles{idx}{end+1}=controlrestangles{c}(j,:);
                    for n=1:4
                        alldata.controlerps_sorted{idx}{cntrlcounter{idx}, n}=controlerps_sorted{c}{n, j};
                        alldata.controlrest_sorted{idx}{cntrlcounter{idx}, n}=controlrest_sorted{c}{n, j};
                    end
                    cntrlcounter{idx}=cntrlcounter{idx}+1;  
                end
            end
        end
    end
end

for type=1:1+length(alldata.controllabels)
    mean_erps_sorted={}; mean_rest_sorted={};
    switch type
        case 1, erpssorted=alldata.erps_sorted; restsorted=alldata.rest_sorted; elecs=alldata.elecs;
        otherwise, erpssorted=alldata.controlerps_sorted{type-1}; restsorted=alldata.controlrest_sorted{type-1}; elecs=alldata.controlelecs{type-1};
    end
    
    for e=1:size(erpssorted,1)
        for n=1:4
            mean_erps_sorted{e,n}=mean(erpssorted{e,n},2); mean_rest_sorted{e,n}=mean(restsorted{e,n},2);
        end
    end
    switch type
        case 1, alldata.mean_erps_sorted=mean_erps_sorted; alldata.mean_rest_sorted=mean_rest_sorted;
        otherwise, alldata.controlmean_erps_sorted{type-1}=mean_erps_sorted; alldata.controlmean_rest_sorted{type-1}=mean_rest_sorted;
    end
    
    bad=[]; 
    for e=1:length(elecs)
        curr=erpssorted(e,:); tmp=[];
        for n=1:4, tmp(n)=size(curr{n},2); end
        if min(tmp)<5, bad(end+1)=e;end
    end
   
    if isempty(bad), continue; end
    disp([num2str(type) ', electrodes with insufficient trial count: ' elecs{bad}]);
    alldata.restrec{type}(bad)=[];
    switch type
        case 1
            alldata.erps_sorted(bad,:)=[]; alldata.rest_sorted(bad,:)=[];
            alldata.erps(bad)=[]; alldata.resterps(bad)=[];
            alldata.erpangles(bad)=[]; alldata.restangles(bad)=[];
            alldata.mean_erps_sorted(bad,:)=[]; alldata.mean_rest_sorted(bad,:)=[];
            alldata.elecs(bad)=[];
        otherwise
            alldata.controlerps_sorted{type-1}(bad,:)=[]; alldata.controlrest_sorted{type-1}(bad,:)=[];
            alldata.controlerps{type-1}(bad)=[]; alldata.controlresterps{type-1}(bad)=[];
            alldata.controlerpangles{type-1}(bad)=[]; alldata.controlrestangles{type-1}(bad)=[];
            alldata.controlmean_erps_sorted{type-1}(bad,:)=[]; alldata.controlmean_rest_sorted{type-1}(bad,:)=[];
            alldata.controlelecs{type-1}(bad)=[]; 
    end
end
cr=alldata.restrec{1}; cr=cr(~cellfun('isempty', cr)); alldata.restrec{1}=cr;
cr=alldata.restrec{2}; cr=cr(~cellfun('isempty', cr)); alldata.restrec{2}=cr;
cr=alldata.restrec{3}; cr=cr(~cellfun('isempty', cr)); alldata.restrec{3}=cr;
end