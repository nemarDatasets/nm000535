function [] = amygComponentTiming(alldata,outputdir)
%%
amygElecs=alldata.controlelecs{1};
elec_amy_n1n2peaks=[];
elec_hc_n1n2peaks=[];
time=[-750:500];exclusionlength= 20;
startidx=find(time>=0, 1) + exclusionlength;

hcsubs={}; hc_grandavgeps={};
for e=1:length(alldata.elecs)
    tmp=strsplit(alldata.elecs{e},'_'); hcsubs{end+1}=tmp{1};
    hc_grandavgeps{e}=zeros(length(alldata.erps{1}{1}),1);
    for phase=1:4
        hc_grandavgeps{e}=hc_grandavgeps{e}+mean(alldata.erps_sorted{e,phase},2);
    end
    hc_grandavgeps{e}=hc_grandavgeps{e}/4;
    [~,locs]=findpeaks(-1* hc_grandavgeps{e}(startidx:end), 'NPeaks',3, 'MinPeakDistance', 50);
    locs=locs+startidx-1; elec_hc_n1n2peaks(e,:)=locs;
end

amysubs={}; amy_grandavgeps={};
for e=1:length(amygElecs)
    tmp=strsplit(amygElecs{e}, '_'); amysubs{end+1}= tmp{1};
    amy_grandavgeps{e}=zeros(length(alldata.erps{1}{1}),1);
    for phase=1:4
        amy_grandavgeps{e}=amy_grandavgeps{e}+mean(alldata.controlerps_sorted{1}{e,phase},2);
    end
    amy_grandavgeps{e}=amy_grandavgeps{e}/4;
     [~,locs]=findpeaks(-1*amy_grandavgeps{e}(startidx:end), 'NPeaks',2, 'MinPeakDistance', 50);
    locs=locs+startidx-1; elec_amy_n1n2peaks(e,:)=locs;
end
%%
%make avg EPs for each subj
subjavg_amyEPs={}; subjavg_hcEPs={};
uniqueAmySubs= unique(amysubs);
hc_n1n2peaks=[]; amy_n1n2peaks=[];

figure(); 
for u=1:length(uniqueAmySubs)
    currsub=uniqueAmySubs{u}; curramyelecidx=find(strcmp(amysubs,currsub));
    subjavg_amyEPs{u}=cellmean(amy_grandavgeps(curramyelecidx));
    sem_amyEPs{u}=std([amy_grandavgeps{curramyelecidx}]')/sqrt(length(curramyelecidx));
     [~,locs]=findpeaks(-1*subjavg_amyEPs{u}(startidx:end), 'NPeaks',2, 'MinPeakDistance', 50);
    locs=locs+startidx-1; amy_n1n2peaks(u,:)=locs;
    
     currhcelecidx=find(strcmp(hcsubs,currsub));
     subjavg_hcEPs{u}=cellmean(hc_grandavgeps(currhcelecidx));
     sem_hcEPs{u}=std([hc_grandavgeps{currhcelecidx}]')/sqrt(length(currhcelecidx));
    [~,locs]=findpeaks(-1*subjavg_hcEPs{u}(startidx:end), 'NPeaks',2, 'MinPeakDistance', 50);
    locs=locs+startidx-1; hc_n1n2peaks(u,:)=locs;
end
%% reprocess data so trials are excluded from analysis if they are excluded from either HC or Amyg channels
indiv_preproc_hcamyg_analysis(alldata, outputdir, amysubs,hcsubs);
%%
hc_avgerp={}; amy_avgerp={};
hc_n1n2peaks={}; amy_n1n2peaks={};
time=[-750:500];exclusionlength= 20;
startidx=find(time>=0, 1) + exclusionlength;

for u=1:length(uniqueAmySubs)
    load(fullfile(outputdir, [uniqueAmySubs{u} '_output_matchExclusions.mat'])); %use the reprocessed data from indiv_preproc_hcamyg_analysis

    %make hc/amy avg erps
    hc_avgerp{u}=[]; amy_avgerp{u}=[];
    hc_n1n2peaks{u}=[]; amy_n1n2peaks{u}=[];
    for e=1:length(erps)
        hc_avgerp{u}(e,:)=cellmean(erps(e,:)); amy_avgerp{u}(e,:)=cellmean(controlerps{1}(e,:));
        [~,locs]=findpeaks(-1*hc_avgerp{u}(e,startidx:end), 'NPeaks',2, 'MinPeakDistance', 50);
        locs=locs+startidx-1; hc_n1n2peaks{u}(e,:)=locs; 
        
        [~,locs]=findpeaks(-1*amy_avgerp{u}(e,startidx:end), 'NPeaks',2, 'MinPeakDistance', 50);
        locs=locs+startidx-1; amy_n1n2peaks{u}(e,:)=locs; 
    end
    [r, p] = corr(hc_n1n2peaks{u}(:,1), amy_n1n2peaks{u}(:,2)); disp(['HC N1 to amy N2: r = ' num2str(r), ', p = ' num2str(p)]);
end
end