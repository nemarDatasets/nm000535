function [estr, gtr, distmean, estmean] = validate_estimated_phase(alldata)
%% Phase estimate validation (w/ randomly generated stimulation-free pseudotrials)
disp('Validating phase estimate (versus ground-truth in stim. free periods)');
sr=1000;
pre_ERP=.75*sr; post_ERP=.5*sr;
thetarange=[3 8];

[b, a] = butter(2, thetarange/(sr/2)); 
restidx={};isi=.1;  groundtruth_angles={};
for e=1:length(alldata.elecs)  
     restidx{e}=[]; i=1;
        while (1+(pre_ERP)+((i-1)*sr*(isi+.2)))< (length(alldata.restrec{1}{e})-post_ERP)
            try
                restidx{e}(end+1)=ceil(1+pre_ERP+1+((i-1)*sr*(isi+(rand()/5))));
                i=i+1;
            catch, break; end
        end
    restidx{e}(1:25)=[]; restidx{e}(end-25:end)=[]; %exclude first and last 5s

    fil=angle(hilbert(filtfilt(b,a,alldata.restrec{1}{e})));
    groundtruth_angles{e}=fil(restidx{e}); 
end

kurtcutoff=2; rest_erps={};
for e=1:length(restidx)
    crestidx=restidx{e};
    exclusions=[]; kurt=[];
    for i=1:length(crestidx)
        bl=mean(alldata.restrec{1}{e}(crestidx(i)-pre_ERP:crestidx(i)-2));
        tmp=alldata.restrec{1}{e}(crestidx(i)-pre_ERP:crestidx(i)+post_ERP)-bl;
        tmp=tmp([1:pre_ERP-5, pre_ERP+12:end]);
        if   min(tmp)<-400 || max(tmp)>400 || abs(diff([min(tmp),max(tmp)]))>800
            exclusions(end+1)= i;
        end
        kurt(i)=kurtosis(tmp);
    end
    clear tmp;
    exclusions=[exclusions find(kurt>(mean(kurt)+kurtcutoff*std(kurt)))];  exclusions=unique(exclusions);
    tmprestidx=crestidx; tmprestidx(exclusions)=[]; 
    groundtruth_angles{e}(exclusions)=[];
    
    for i=1:length(tmprestidx) %dummy EPs
        bl=mean(alldata.restrec{1}{e}(tmprestidx(i)-pre_ERP:tmprestidx(i)-2)); 
        rest_erps{e}(i,:)=alldata.restrec{1}{e}(tmprestidx(i)-pre_ERP:tmprestidx(i)+post_ERP)-bl;
    end
end
% add average stimulation artifact and EP
for e=1:length(alldata.elecs) 
    meanerp=mean(alldata.erps_sorted{e,1},2)+mean(alldata.erps_sorted{e,2},2)+mean(alldata.erps_sorted{e,3},2)+mean(alldata.erps_sorted{e,4},2);
    meanerp=meanerp./4;
    for i=1:size(rest_erps{e},1)
        rest_erps{e}(i,:)=[rest_erps{e}(i,1:pre_ERP), rest_erps{e}(i,pre_ERP+1:end)+meanerp(pre_ERP+1:end)'];
    end
end
% get stimulation-method phase angles
[b, a] = butter(2, thetarange/(sr/2)); 
for e=1:length(rest_erps)
    tmperpangles=[];
    for i=1:size(rest_erps{e},1)
        preERP_filtsplerps=filtfilt(b,a,rest_erps{e}(i,1:pre_ERP+50)); 
        cang=angle(hilbert(preERP_filtsplerps)); tmperpangles(end+1)=cang(pre_ERP);
    end
    estimate_angles{e}=tmperpangles;
end
%
dists={};
for e=1:length(rest_erps)
    try
        dists{e}= circ_dist(estimate_angles{e}, groundtruth_angles{e});
    catch
            dists{e}= circ_dist(estimate_angles{e}, groundtruth_angles{e}');
    end
end
%
ctrs=[0 pi/2 pi 3*pi/2];
estimate_sorted={}; gt_sorted={}; for i=1:length(ctrs), for ch=1:length(estimate_angles), estimate_sorted{i,ch}=[]; gt_sorted{i,ch}=[]; end; end

    for e=1:length(estimate_angles)
    meanerp=mean(alldata.erps_sorted{e,1},2)+mean(alldata.erps_sorted{e,2},2)+mean(alldata.erps_sorted{e,3},2)+mean(alldata.erps_sorted{e,4},2);
    meanerp=meanerp./4;
        cr=estimate_angles{e};
        for i=1:length(cr)
            dist=circ_dist(cr(i),ctrs); 
            [~,sortidx]=min(abs(dist)); 
            estimate_sorted{sortidx, e}(:,end+1)= [rest_erps{e}(i,1:pre_ERP), rest_erps{e}(i,pre_ERP+1:end)-meanerp(pre_ERP+1:end)'];
        end
        
        cr=groundtruth_angles{e};
        for i=1:length(cr)
            dist=circ_dist(cr(i),ctrs); 
            [~,sortidx]=min(abs(dist)); 
            gt_sorted{sortidx, e}(:,end+1)= [rest_erps{e}(i,1:pre_ERP), rest_erps{e}(i,pre_ERP+1:end)-meanerp(pre_ERP+1:end)'];
        end
    end
    
    time=[-750:500];
    colors=[0 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.9290 0.6940 0.1250; 0.4940 0.1840 0.5560 ];

    close all
    figure();
    for n=1:4
        tmp=zeros(1251,1); tmpsem=[]; ctr=0;
        for e=1:length(estimate_angles)
            try
            tmp=tmp+mean(gt_sorted{n,e},2);ctr=ctr+1;
            tmpsem(ctr,:)=mean(gt_sorted{n,e},2);
            catch
            end
        end
        tmp=tmp/ctr; tmpsem=std(tmpsem)./sqrt(ctr);
        semplot(tmp', tmpsem, time,colors(n,:),0); hold on;
    end; xline(0);title('Ground truth'); ylim([-50 50]);xlim([-200 500]);axis ij; 
    
    figure();
    for n=1:4
        tmp=zeros(1251,1); ctr=0;
        for e=1:length(estimate_angles)
            try
            tmp=tmp+mean(estimate_sorted{n,e},2); ctr=ctr+1;
            tmpsem(ctr,:)=mean(gt_sorted{n,e},2);
            catch
            end
        end
        tmp=tmp/ctr;tmpsem=std(tmpsem)./sqrt(ctr);
        semplot(tmp', tmpsem, time,colors(n,:),0); hold on;
        hold on;
    end; xline(0);title('Estimate');ylim([-50 50]);xlim([-200 500]); axis ij; 
%

for e=1:length(alldata.elecs)
    gt_otestp(e)=circ_otest(groundtruth_angles{e});
end
for e=1:length(alldata.elecs)
    est_otestp(e)=circ_otest(estimate_angles{e});
end
%
gtmean=[]; gtr=[]; gtul=[]; gtll=[];
for e=1:length(alldata.elecs)
    try gtmean(e)=circ_mean(groundtruth_angles{e}); 
    catch,gtmean(e)=circ_mean(groundtruth_angles{e}'); 
    end
    try gtr(e)=circ_r(groundtruth_angles{e});
    catch, gtr(e)=circ_r(groundtruth_angles{e}');
    end
end

estmean=[]; estr=[]; 
for e=1:length(alldata.elecs)
    try estmean(e)=circ_mean(estimate_angles{e}); 
    catch,estmean(e)=circ_mean(estimate_angles{e}'); 
    end
    try estr(e)=circ_r(estimate_angles{e});
    catch, estr(e)=circ_r(estimate_angles{e}');
    end
end

distmean=[]; distr=[];
for e=1:length(alldata.elecs)
    try distmean(e)=circ_mean(dists{e}); 
    catch,distmean(e)=circ_mean(dists{e}'); 
    end
    try distr(e)=circ_r(dists{e});
    catch, distr(e)=circ_r(dists{e}'); 
    end
end

figure();
for e=1:length(alldata.elecs)
    polarplot([0, distmean(e)],[0, distr(e)], 'LineWidth',2); hold on;
end; title('Discrepancy means and mean resultant vector length');rlim([0 .7])
end