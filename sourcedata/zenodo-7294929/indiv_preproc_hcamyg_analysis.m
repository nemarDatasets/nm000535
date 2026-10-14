function [] = indiv_preproc_hcamyg_analysis(alldata, outputdir, amysubs, hcsubs)
%%
%alternative preprocessing which excludes a trial from ALL CHANNELS if it
%should be excluded from any channel in the analysis. Assess only channels 
%included in the main analysis (i.e., with >200 trials after channel-specific exclusions).
%**Used for the amyg-hc component timing analysis
subjs=alldata.subjs; sr=1000; pre_ERP=.75*sr; post_ERP=.5*sr; thetarange=[3 8];
for s=1:length(subjs)
    clearvars -except reftype subjs s isBL sr pre_ERP post_ERP thetarange outputdir amysubs hcsubs alldata
    
    subj=subjs{s}; 
    if ~contains(amysubs, subj), continue; end
    
    disp(['Loading data for ' subj '...']);
    load([outputdir subj '.mat']);

    data.globalref=cellmean(data.eeg_raw(data.refidx));
    for i=1:length(data.eeg_raw)
        data.eeg{i}=data.eeg_raw{i}-data.globalref;
    end
    data.stim = data.stim-data.globalref;
    
    %analyze only elecs that are included in the main analysis (i.e., with
    %>200 trials after channel-specific exclusions)
    hcelecs=alldata.elecs(find(strcmp(hcsubs,subj)==1));
    for h=1:length(hcelecs)
        tmp=strsplit(hcelecs{h},'_'); hcelecs{h}=tmp{2};
    end
    data.hcchans=hcelecs;
  
    amyelecs=alldata.controlelecs{1}(find(strcmp(amysubs,subj)==1));
    for a=1:length(amyelecs)
        tmp=strsplit(amyelecs{a},'_'); amyelecs{a}=tmp{2};
    end
    data.controlchans{1}=amyelecs;

    disp('Epoching trials and excluding by kurtosis...');
    kurtcutoff=2; %std above mean
    data.erps={}; data.rest_erps={};
    data.controlerps={}; data.controlrest_erps={};
    data.numerps=[]; data.numrest=[]; data.numcontrolerps=[]; data.numcontrolrest=[];
    
    exclusions=[];
    for type=1:2
        switch type
            case 1, currchans=data.hcchans;
            otherwise, currchans=data.controlchans{type-1};
        end
        if isempty(currchans), continue; end
        
        tmperp={};
        % generate stim ERPS
        %THIS SECTION MODIFIED FROM INDIV_PREPROC.M
        for c=1:length(currchans)
            ch=find(strcmp(data.labels,currchans{c})==1); kurt=[]; ctr=1;
            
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
            exclusions=[exclusions find(kurt>(mean(kurt)+kurtcutoff*std(kurt)))];
        end
         
    end
    
    exclusions=unique(exclusions); tmpstimidx=data.stimidx; tmpstimidx(exclusions)=[];
    for type=1:2
        switch type
            case 1, currchans=data.hcchans;
            otherwise, currchans=data.controlchans{1};
        end
        
        tmperp={};
        for c=1:length(currchans)
            ch=find(strcmp(data.labels,currchans{c})==1);  
            for i=1:length(tmpstimidx)
               bl=mean(data.eeg{ch}(tmpstimidx(i)-pre_ERP:tmpstimidx(i)-2));
               tmperp{i,c}=data.eeg{ch}(tmpstimidx(i)-pre_ERP:tmpstimidx(i)+post_ERP)-bl;
            end
        end
          switch type
               case 1, data.erps=tmperp; data.numerps=length(tmpstimidx);
               otherwise,data.controlerps{1}=tmperp; data.numcontrolerps{1}=length(tmpstimidx);
          end
    end
    
    %%
    disp('Saving...');
    labels=data.labels;
    erps=data.erps; try controlerps=data.controlerps; catch, controlerps={}; end

    hcchans=data.hcchans; try controlchans=data.controlchans; catch, controlchans={}; end
    try controllabels=data.controllabels; catch, controllabels={}; end
    save([outputdir subj '_output_matchExclusions.mat'], ...
        'hcchans', 'controlchans', ...
        'erps', 'controlerps', ...
        'labels', ...
        'controllabels','-v7.3');
end
end