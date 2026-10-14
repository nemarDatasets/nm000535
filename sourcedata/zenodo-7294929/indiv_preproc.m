function [] = indiv_preproc(outputdir, subjs, reftype)
 sr=1000; pre_ERP=.75*sr; post_ERP=.5*sr; thetarange=[3 8];
for s=1:length(subjs)
    close all;
    clearvars -except reftype subjs s isBL sr pre_ERP post_ERP thetarange outputdir
    subj=subjs{s}; disp(['Loading data for ' subj '...']);
    load([outputdir subj '.mat']);
    
    switch reftype
        case 'globalavg'
            data.globalref=cellmean(data.eeg_raw(data.refidx));
            for i=1:length(data.eeg_raw)
                data.eeg{i}=data.eeg_raw{i}-data.globalref;
            end
            data.stim = data.stim-data.globalref;
        case 'bipolar'
            for i=1:length(data.eeg_raw)
                crlabel= data.labels{i};
                
                isHCchan = find(strcmp(crlabel, data.hcchans));
                try isAMYchan = find(strcmp(crlabel, data.controlchans{1})); catch, isAMYchan= []; end
                try isPFCchan = find(strcmp(crlabel, data.controlchans{2})); catch, isPFCchan= []; end
                
                if ~isempty(isHCchan)
                    reflabel = data.hcchans_bipref{isHCchan};
                    refidx = find(strcmp(data.labels,reflabel)==1);
                    data.eeg{i}=data.eeg_raw{i}-data.eeg_raw{refidx};
                elseif ~isempty(isAMYchan)
                    reflabel = data.controlchans_bipref{1}{isAMYchan};
                    refidx = find(strcmp(data.labels,reflabel)==1);
                    data.eeg{i}=data.eeg_raw{i}-data.eeg_raw{refidx};
                elseif ~isempty(isPFCchan)
                    reflabel = data.controlchans_bipref{2}{isPFCchan};
                    refidx = find(strcmp(data.labels,reflabel)==1);
                    data.eeg{i}=data.eeg_raw{i}-data.eeg_raw{refidx};
                else
                    data.eeg{i}=[];
                end
            end  
            refidx = find(strcmp(data.labels, data.stim_bipref)==1);
            data.stim=data.stim - data.eeg_raw{refidx};
    end
    
    data.restidx=[];
    for r=1:length(data.restperiod)
        restperiod=data.restperiod{r}; isi=.2; i=1;
        while (restperiod(1)+(pre_ERP)+((i-1)*sr*isi))<(restperiod(2)-post_ERP)
            data.restidx(end+1)=restperiod(1)+pre_ERP+1+((i-1)*sr*isi);
            i=i+1;
        end
    end
    clear restperiod isi i r ch;
    
    disp('Epoching trials and excluding by kurtosis...');
    kurtcutoff=2; %std above mean
    data.erps={}; data.rest_erps={};
    data.controlerps={}; data.controlrest_erps={};
    data.numerps=[]; data.numrest=[]; data.numcontrolerps=[]; data.numcontrolrest=[];
    
    for type=1:1+length(data.controllabels)
        switch type
            case 1, currchans=data.hcchans;
            otherwise, currchans=data.controlchans{type-1};
        end
        if isempty(currchans), continue; end
        
        tmperp={};
        % generate stim ERPS
        for c=1:length(currchans)
            ch=find(strcmp(data.labels,currchans{c})==1); kurt=[]; ctr=1; exclusions=[];
            
            for i=1:length(data.stimidx)
                bl=mean(data.eeg{ch}(data.stimidx(i)-pre_ERP:data.stimidx(i)-2));
                tmp=data.eeg{ch}(data.stimidx(i)-pre_ERP:data.stimidx(i)+post_ERP)-bl;
                tmp=tmp([1:pre_ERP-5, pre_ERP+12:end]);
                if   min(tmp)<-400 || max(tmp)>400 || abs(diff([min(tmp),max(tmp)]))>800
                    exclusions(end+1)= i;
                end
                kurt(i)=kurtosis(tmp);
            end
            kurttmp=find(kurt>(mean(kurt)+kurtcutoff*std(kurt)));
            
            exclusions=[exclusions find(kurt>(mean(kurt)+kurtcutoff*std(kurt)))]; exclusions=unique(exclusions);
            tmpstimidx=data.stimidx; tmpstimidx(exclusions)=[];
            
            for i=1:length(tmpstimidx)
                bl=mean(data.eeg{ch}(tmpstimidx(i)-pre_ERP:tmpstimidx(i)-2));
                tmperp{ctr,c}=data.eeg{ch}(tmpstimidx(i)-pre_ERP:tmpstimidx(i)+post_ERP)-bl;
                ctr=ctr+1;
            end
            switch type
                case 1, data.numerps(c)=ctr-1;
                otherwise, data.numcontrolerps{type-1}(c)=ctr-1;
            end
        end
        switch type
            case 1, data.erps=tmperp; cnum=data.numerps;
            otherwise, data.controlerps{type-1}=tmperp; cnum=data.numcontrolerps{type-1};
        end
        
        tmperp={};
        for c=1:length(currchans)
            ch=find(strcmp(data.labels,currchans{c})==1); exclusions=[]; kurt=[]; ctr=1;
            for i=1:length(data.restidx)
                bl=mean(data.eeg{ch}(data.restidx(i)-pre_ERP:data.restidx(i)-2));
                tmp=data.eeg{ch}(data.restidx(i)-pre_ERP:data.restidx(i)+post_ERP)-bl;
                tmp=tmp([1:pre_ERP-5, pre_ERP+12:end]);
                if   min(tmp)<-400 || max(tmp)>400 || abs(diff([min(tmp),max(tmp)]))>800
                    exclusions(end+1)= i;
                end
                kurt(i)=kurtosis(tmp);
            end
            exclusions=[exclusions find(kurt>(mean(kurt)+kurtcutoff*std(kurt)))];  exclusions=unique(exclusions);
            tmprestidx=data.restidx; tmprestidx(exclusions)=[];
            
            for i=1:length(tmprestidx) %dummy EPs
                bl=mean(data.eeg{ch}(tmprestidx(i)-pre_ERP:tmprestidx(i)-2));
                tmperp{ctr,c}=data.eeg{ch}(tmprestidx(i)-pre_ERP:tmprestidx(i)+post_ERP)-bl;
                ctr=ctr+1;
            end
            switch type
                case 1, data.numrest(c)=ctr-1;
                otherwise, data.numcontrolrest{type-1}(c)=ctr-1;
            end
        end
        
        switch type
            case 1, data.rest_erps=tmperp; cnumrest=data.numrest;
            otherwise, data.controlrest_erps{type-1}=tmperp; cnumrest=data.numcontrolrest{type-1};
        end
        
        for ch=length(currchans):-1:1
            if cnum(ch) <200
                switch type
                    case 1
                        try data.hcchans{ch}=[]; data.erps(:,ch)=[]; data.rest_erps(:,ch)=[];  data.numerps(ch)=[]; data.numrest(ch)=[];
                        catch, data.hcchans{ch}=[]; data.rest_erps(:,ch)=[]; data.numerps(ch)=[]; data.numrest(ch)=[]; end
                    otherwise
                        try data.controlchans{type-1}{ch}=[]; data.controlerps{type-1}(:,ch)=[]; data.controlrest_erps{type-1}(:,ch)=[]; data.numcontrolerps{type-1}(ch)=[]; data.numcontrolrest{type-1}(ch)=[];
                        catch, data.controlchans{type-1}{ch}=[]; data.controlrest_erps{type-1}(:,ch)=[]; data.numcontrolerps{type-1}(ch)=[]; data.numcontrolrest{type-1}(ch)=[]; end
                end
            end
            switch type
                case 1
                    data.hcchans=data.hcchans(~cellfun('isempty', data.hcchans));
                otherwise
                    data.controlchans{type-1}=data.controlchans{type-1}(~cellfun('isempty', data.controlchans{type-1}));
            end
        end
    end
    
    data.restrec={};
    data.stimrestrec={};
    maxlength=-1; cidx=-1;
    for r=1:length(data.restperiod)
        clength=data.restperiod{r}(2)-data.restperiod{r}(1);
        if clength > maxlength
            maxlength = clength;
            cidx = r;
        end
    end
    
    for type=1:1+length(data.controllabels)
        switch type
            case 1, currchans=data.hcchans;
            otherwise, currchans=data.controlchans{type-1};
        end
        
        for e=1:length(currchans)
            ch=find(strcmp(data.labels,currchans{e})==1);
            data.restrec{type}{e}=data.eeg{ch}(data.restperiod{cidx}(1):data.restperiod{cidx}(2));
        end
        data.stimrestrec=data.stim(data.restperiod{cidx}(1):data.restperiod{cidx}(2));
    end
    %%
    close all
    disp('Filtering...');
    [b, a] = butter(2, thetarange/(sr/2));
    for type=1:1+length(data.controllabels)
        tmperpangles={}; tmprestangles={};
        switch type
            case 1, chans=data.hcchans; dspl=data.erps; dsplrest=data.rest_erps; num=data.numerps; numrest=data.numrest;
            otherwise, if isempty(data.controlchans{type-1}), continue; else, chans=data.controlchans{type-1}; dspl=data.controlerps{type-1}; dsplrest= data.controlrest_erps{type-1}; num=data.numcontrolerps{type-1}; numrest=data.numcontrolrest{type-1}; end
        end
        
        for ch=1:length(chans) %stim
            for i=1:num(ch)
                preERP_filtsplerps=filtfilt(b,a,dspl{i,ch}(1:pre_ERP+50));
                cang=angle(hilbert(preERP_filtsplerps));
                tmperpangles{ch,i}=cang(pre_ERP);
            end
            for i=1:numrest(ch)
                preERP_filtrestsplerps=filtfilt(b,a,dsplrest{i,ch}(1:pre_ERP+50));
                cang=angle(hilbert(preERP_filtrestsplerps));
                tmprestangles{ch,i}=cang(pre_ERP);
            end
        end
        
        switch type
            case 1, data.erpangles=tmperpangles; data.restangles=tmprestangles;
            otherwise, data.controlerpangles{type-1}=tmperpangles; data.controlrestangles{type-1}=tmprestangles;
        end
    end
    clear num type cang b a preERP_f* dspl* i chans
    %
    disp('Phase sorting...');
    ctrs=[0 pi/2 pi 3*pi/2];
    for type=1:1+length(data.controllabels)
        switch type
            case 1, chans=data.hcchans; angs=data.erpangles; restangs=data.restangles; derps= data.erps; drest=data.rest_erps; nerps=data.numerps; nrest=data.numrest;
            otherwise, if isempty(data.controlchans{type-1}), continue; else, chans=data.controlchans{type-1}; angs=data.controlerpangles{type-1}; restangs=data.controlrestangles{type-1}; derps=data.controlerps{type-1}; drest=data.controlrest_erps{type-1}; nerps=data.numcontrolerps{type-1}; nrest=data.numcontrolrest{type-1}; end
        end
        tmprest_sorted={}; tmperps_sorted={};for i=1:length(ctrs), for ch=1:length(chans), tmpangs_sorted{i,ch}=[];tmperps_sorted{i,ch}=[]; tmprest_sorted{i,ch}=[]; end; end
        
        for ch=1:length(chans)
            cr=angs(ch,:);
            for i=1:nerps(ch)
                dists=circ_dist(cr{i},ctrs);
                [~,sortidx]=min(abs(dists));
                tmperps_sorted{sortidx, ch}(:,end+1)= derps{i,ch};
            end
        end
        
        for ch=1:length(chans)
            cr=restangs(ch,:);
            for i=1:nrest(ch)
                dists=circ_dist(cr{i},ctrs);
                [~,sortidx]=min(abs(dists));
                tmprest_sorted{sortidx, ch}(:,end+1)=drest{i,ch};
            end
        end
        
        switch type
            case 1, data.rest_sorted=tmprest_sorted;  data.erps_sorted=tmperps_sorted;
            otherwise, data.controlrest_sorted{type-1}=tmprest_sorted; data.controlerps_sorted{type-1}=tmperps_sorted;
        end
    end
    clear c cr ch i tmp type angs restangs derps drest chans dists sortidx
    
    disp('Saving...');
    labels=data.labels;
    erps=data.erps; try controlerps=data.controlerps; catch, controlerps={}; end
    restrec=data.restrec; stimrestrec=data.stimrestrec;
    rest_erps=data.rest_erps; try controlresterps=data.controlrest_erps; catch, controlresterps={}; end
    erpangles=data.erpangles; try controlerpangles= data.controlerpangles; catch, controlerpangles={}; end
    restangles=data.restangles; try controlrestangles=data.controlrestangles; catch, controlrestangles={}; end
    rest_sorted=data.rest_sorted; try controlrest_sorted=data.controlrest_sorted; catch, controlrest_sorted={}; end
    erps_sorted=data.erps_sorted; try controlerps_sorted=data.controlerps_sorted; catch, controlerps_sorted={}; end
    hcchans=data.hcchans; try controlchans=data.controlchans; catch, controlchans={}; end
    try controllabels=data.controllabels; catch, controllabels={}; end
    save([outputdir subj '_output_' reftype '.mat'], ...
        'hcchans', 'controlchans', ...
        'erps', 'controlerps', ...
        'rest_erps', 'controlresterps', ...
        'erpangles', 'controlerpangles', ...
        'restangles', 'controlrestangles', ...
        'rest_sorted', 'controlrest_sorted', ...
        'erps_sorted', 'controlerps_sorted', ...
        'labels', 'restrec', 'stimrestrec', ...
        'controllabels','-v7.3');
end
end