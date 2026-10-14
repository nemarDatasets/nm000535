function [n1n2range, controln1n2range, n1amps, n1corramps, n2amps, n2corramps, zcirc, rhos, timepoint_r, timepoint_restr] = componentAnalysis(alldata)
%%
sr=1000; time=[-750:500];
controln1n2range={};
for type=1:3
    switch type
        case 1, n1n2range=find_inflection_points(alldata.mean_erps_sorted, time, sr);tit='HC';
          %n1n2range{1}=[650 750]; %to test pre-stimulation amplitude differences
        otherwise, controln1n2range{type-1}=find_inflection_points(alldata.controlmean_erps_sorted{type-1}, time, sr); tit=alldata.controllabels{type-1};
          %controln1n2range{type-1}{1}=[650 750]; %to test pre-stimulation amplitude differences
    end
    title(tit);
end
%%
n1amps={}; n2amps={}; n1corramps={}; n2corramps={}; zcirc={}; rhos={}; timepoint_r={}; timepoint_restr={};
for type=1:3
    clearvars -except time sr alldata n1n2range controln1n2range type n1amps n2amps n1corramps n2corramps zcirc rhos timepoint_r timepoint_restr
    switch type
        case 1, elecs=alldata.elecs; erpssorted=alldata.erps_sorted; restsorted=alldata.rest_sorted; erps=alldata.erps; resterps=alldata.resterps; range=n1n2range; erpangles=alldata.erpangles; restangles=alldata.restangles; meanerpssorted=alldata.mean_erps_sorted; meanrestsorted=alldata.mean_rest_sorted; tit='HC';
        otherwise, elecs=alldata.controlelecs{type-1}; erpssorted=alldata.controlerps_sorted{type-1}; restsorted=alldata.controlrest_sorted{type-1}; erps=alldata.controlerps{type-1}; resterps=alldata.controlresterps{type-1}; range=controln1n2range{type-1}; erpangles=alldata.controlerpangles{type-1}; restangles=alldata.controlrestangles{type-1}; meanerpssorted=alldata.controlmean_erps_sorted{type-1}; meanrestsorted=alldata.controlmean_rest_sorted{type-1}; tit=alldata.controllabels{type-1};
    end
    withinelec_pks_sorted={}; withinelec_restpks_sorted={};
    n1means=[]; n1meansrest=[]; n2means=[]; n2meansrest=[];
    zcirc{type}=[]; rhos{type}=[];
    for e=1:length(elecs) %calc amplitude over timeperiods of interest
        for n=1:4
            curr_erps=erpssorted{e,n}; curr_rest=restsorted{e,n};
            for t=1:size(curr_erps,2)
                for p=1:2, withinelec_pks_sorted{e,n,p}(t)= mean(curr_erps(range{p}(1):range{p}(2),t)); end
            end
            for t=1:size(curr_rest,2)
                for p=1:2, withinelec_restpks_sorted{e,n,p}(t)= mean(curr_rest(range{p}(1):range{p}(2),t)); end
            end
            n1means(e,n)=mean(withinelec_pks_sorted{e,n,1}); n2means(e,n)=mean(withinelec_pks_sorted{e,n,2});
            n1meansrest(e,n)=mean(withinelec_restpks_sorted{e,n,1}); n2meansrest(e,n)=mean(withinelec_restpks_sorted{e,n,2});
        end
    end
    clear tmp curr_rest curr_erps p t e
    
    withinelec_pks={}; withinelec_restpks={};
    for e=1:length(elecs) %calc amplitude over timeperiods of interest
        curr_erps=erps{e}; curr_rest=resterps{e};
        for p=1:2
            for t=1:length(curr_erps)
                tmp=curr_erps{t}; if isempty(tmp), withinelec_pks{e,p}(t)=NaN; continue; end
                withinelec_pks{e,p}(t)=mean(tmp(range{p}(1):range{p}(2)));
            end
            for t=1:length(curr_rest)
                tmp=curr_rest{t};if isempty(tmp), withinelec_restpks{e,p}(t)=NaN; continue; end
                withinelec_restpks{e,p}(t)=mean(tmp(range{p}(1):range{p}(2)));
            end
        end
    end
    clear tmp curr_rest curr_erps p t e
    
    withinelec_pkssorted={}; withinelec_restpkssorted={}; withinelec_corrpkssorted={};
    ctrs=0:pi/2:(3*pi/2);
    for e=1:length(elecs)
        for s=1:length(ctrs)
            for p=1:2
                withinelec_pkssorted{e,s,p}=[]; withinelec_restpkssorted{e,s,p}=[]; withinelec_corrpkssorted{e,s,p}=[];
            end
        end
    end
    
    for e=1:length(elecs)
        crerp=erpangles{e}; crrest=restangles{e};
        for i=1:length(crrest)
            if isempty(crrest{i}), continue; end
            dists=circ_dist(crrest{i},ctrs); [~,sortidx]=min(abs(dists));
            for p=1:2, withinelec_restpkssorted{e,sortidx,p}(end+1)=withinelec_restpks{e,p}(i); end
        end
        
        for i=1:length(crerp)
            if isempty(crerp{i}), continue; end
            dists=circ_dist(crerp{i},ctrs); [~,sortidx]=min(abs(dists));
            for p=1:2
                withinelec_pkssorted{e,sortidx,p}(end+1)=withinelec_pks{e,p}(i);
                withinelec_corrpkssorted{e,sortidx,p}(end+1)=withinelec_pks{e,p}(i)-mean(withinelec_restpkssorted{e,sortidx,p});
            end
        end
    end
    
    meanamps=[];
    for e=1:length(elecs)
        for p=1:2
            for c=1:length(ctrs)
                meanamps(c,e,p)=mean(withinelec_pkssorted{e,c,p});
                meanrestamps(c,e,p)=mean(withinelec_restpkssorted{e,c,p});
                meancorramps(c,e,p)=mean(withinelec_corrpkssorted{e,c,p});
            end
        end
    end
    n1amps{type}=squeeze(meanamps(:,:,1)); n2amps{type}=squeeze(meanamps(:,:,2));
    n1restamps{type}=squeeze(meanrestamps(:,:,1)); n2restamps{type}=squeeze(meanrestamps(:,:,2));
    n1corramps{type}=squeeze(meancorramps(:,:,1)); n2corramps{type}=squeeze(meancorramps(:,:,2));

    colors={[0, 0.4470, 0.7410],[0.8500, 0.3250, 0.0980], [0.9290, 0.6940, 0.1250], [0.4940, 0.1840, 0.5560], [0.4660, 0.6740, 0.1880], [0.3010, 0.7450, 0.9330], [0.6350, 0.0780, 0.1840], [0, 0,0]};
    for p=1:2
        figure();
        switch p
            case 1, cp='raw_EP'; case 2, cp='isolated_response';
        end
        ha = tight_subplot(1,2,[0 0],[.1 .12],[.1 .05]);
        for t=1:2
            if t==1
                if p==1, camp=n1amps{type};  else, camp=n1corramps{type}; end; ctit='N1';
            else
                if p==1, camp=n2amps{type}; else, camp=n2corramps{type}; end; ctit='N2';
            end
            axes(ha(t));
            for e=1:length(camp(1,:))
                tmp=strsplit(elecs{e},'_'); s=find(strcmp(alldata.subjs, tmp{1}));
                scatter(1+(0.25*s), camp(1,e)-camp(3,e), 20, colors{s},'filled'); hold on
            end

            xticks([]); xticklabels({}); title(ctit); xlim([-2 6]);
            if t==2, yticks([]); else, ylabel('uV'); end
            hold on;  set(gca,'XTickLabel',{' '}); axis ij
            ylim([-70 70]); yline(0, ':', 'LineWidth', 2); yline(mean(camp(1,:)-camp(3,:)), 'r', 'LineWidth', 2);
        end
        linkaxes(ha); sgtitle(['Peak - trough amplitudes ' cp ', ' tit]);
        set(gcf,'Position', [100 100 200 200]);
        saveas(gcf, [tit 'peak-trough_' cp '.png']);
    end

    for p=1:2
        figure();
        switch p
            case 1, cp='raw EP'; case 2, cp='isolated response';
        end
        ha = tight_subplot(1,2,[0 0],[.1 .12],[.1 .05]);
        for t=1:2
            if t==1
                if p==1, camp=n1amps{type};  else, camp=n1corramps{type}; end; ctit='N1';
            else
                if p==1, camp=n2amps{type}; else, camp=n2corramps{type}; end; ctit='N2';
            end
            axes(ha(t));
            for e=1:length(camp(1,:))
                tmp=strsplit(elecs{e},'_'); s=find(strcmp(alldata.subjs, tmp{1}));
                scatter(1+(0.25*s), camp(2,e)-camp(4,e), 20, colors{s},'filled'); hold on
            end

            xticks([]); xticklabels({}); title(ctit); xlim([-2 6]);
            if t==2, yticks([]); else, ylabel('uV'); end
            hold on;  set(gca,'XTickLabel',{' '}); axis ij
            ylim([-70 70]); yline(0, ':', 'LineWidth', 2); yline(mean(camp(2,:)-camp(4,:)), 'r', 'LineWidth', 2);
        end
        linkaxes(ha); sgtitle(['Falling - rising amplitudes ' cp ', ' tit]);
         set(gcf,'Position', [100 100 200 200]);
        saveas(gcf, [tit 'falling-rising_' cp '.png']);
    end
        
    %%
        permrhos=[]; 
        disp(['Permutation testing the circular-linear (phase/component amplitude) correlations. Region: ' tit]);
        numperms=500;
        for e=1:length(elecs)
            currangles=erpangles{e}; currangles=cell2mat(currangles(~cellfun('isempty',currangles)));
            for np=1:numperms
                cidx=randperm(length(currangles)); permangles=currangles(cidx);
                for p=1:2
                    currpks=withinelec_pks{e,p}; currpks=currpks(~isnan(currpks));
                    [permrhos(np,e,p), ~] = circ_corrcl(permangles, currpks);
                end
            end
        end
       
    clear currvalsrest currvals c i e
    for e=1:length(elecs)
        for p=1:2
            if isempty(range{p}), zcirc{type}(e,p)=NaN; continue; end
            tmp=withinelec_pks{e,p}; tmp=tmp(~isnan(tmp));
            crho=circ_corrcl(cell2mat(erpangles{e}),tmp); rhos{type}(e,p)=crho;
            zcirc{type}(e,p)=(crho-mean(permrhos(:,e,p)))/std(permrhos(:,e,p));
        end
    end
    
    %for each electrode, calculate circ-lin R at every timepoint
    timepoint_r{type}=[]; timepoint_restr{type}=[]; timepoint_z=[]; %each electrode gets a z-score
    for e=1:length(elecs)
        currangles=erpangles{e};currangles=cell2mat(currangles(~cellfun('isempty',currangles)));   
        currrestangles=restangles{e}; currrestangles=cell2mat(currrestangles(~cellfun('isempty', currrestangles)));
        currerps=erps{e}; currrest=resterps{e};
        for t=1:length(time)
            tp_vals=[]; tp_restvals=[];
            for ep=1:length(currerps)
                try tp_vals(ep) = currerps{ep}(t);
                catch, break; end
            end
            for ep=1:length(currrest)
                try tp_restvals(ep) = currrest{ep}(t);
                catch, break; end
            end
            timepoint_r{type}(e,t) = circ_corrcl(currangles, tp_vals);
            timepoint_restr{type}(e,t)= circ_corrcl(currrestangles, tp_restvals);  
        end
    end
    
  
    %%
    figure();
    peaktroughdiff=[];
    for i=1:3
        switch i
            case 1
                tite='Stimulation (SEM, a.u.)';
                for e=1:length(elecs), peaktroughdiff(e,:)=(meanerpssorted{e,1})-(meanerpssorted{e,3}); end
                ptdiffpvals=[];
                for j=1:length(peaktroughdiff),[~,ptdiffpvals(j)]=ttest(peaktroughdiff(:,j)); end
            case 2
                tite='Dummy (SEM, a.u.)';
                for e=1:length(elecs), peaktroughdiff(e,:)=(meanrestsorted{e,1})-(meanrestsorted{e,3}); end
                ptdiffpvals=[];
                for j=1:length(peaktroughdiff),[~,ptdiffpvals(j)]=ttest(peaktroughdiff(:,j)); end
            case 3
                tite='Difference (SEM, a.u.)';
                for e=1:length(elecs), peaktroughdiff(e,:)=(meanerpssorted{e,1}-meanrestsorted{e,1})-(meanerpssorted{e,3}-meanrestsorted{e,3}); end
                ptdiffpvals=[];
                for j=1:length(peaktroughdiff),[~,ptdiffpvals(j)]=ttest(peaktroughdiff(:,j)); end
        end
        
        pcol=mean(peaktroughdiff,1); csem=std(peaktroughdiff)/sqrt(size(peaktroughdiff,1));
      
        subplot(3,1,i);
        ca=[-8 8]; caxis(ca); colorbar();
        
        tmp=cellmean(meanerpssorted(:,1))+cellmean(meanerpssorted(:,2))+cellmean(meanerpssorted(:,3))+cellmean(meanerpssorted(:,4)); tmp=tmp./4; %grand-average EP
        thresh=0.05; pvalscat=find(ptdiffpvals<thresh);
        scatter(time,tmp, 5, pcol, 'filled'); axis ij; hold on;
        

        for p=1:length(pcol)
            cx=[time(p)-.5, time(p)+0.5];
            curve1=[tmp(p)+5*csem(p) tmp(p)+5*csem(p)] ; curve2=[tmp(p)-5*csem(p) tmp(p)-5*csem(p)];
            fill([cx, fliplr(cx)], [curve2, fliplr(curve1)], pcol(p), 'FaceAlpha', 0.2, 'EdgeColor', 'none'); hold on;
        end
        
        xlim([-200 500]);caxis(ca);cb(i)=colorbar; set(get(cb(i),'label'), 'string', 'Peak-trough amp. difference. * p<=0.05');
        ylim([-60 40]);
        
        scatter(time(pvalscat),-60*ones(1,length(pvalscat)), '*')
        
        xline(range{1}(1)-750, 'r'); xline(range{1}(2)-750,'r'); xline(range{2}(1)-750, 'g'); xline(range{2}(2)-750,'g'); %draw component boundaries
        yticks([]); ylabel(tite);
    end
    sgtitle([tit ', peak-trough amp. difference over time']);
    xlabel('Time (ms)');
end
disp('Component amplitude comparison by phase bin:')
for t=1:3
    if t==1, tit='hc'; else, tit=alldata.controllabels{t-1}; end; disp(['Region: ' tit]);
    if t==1, tmp=n1n2range; else, tmp=controln1n2range{t-1}; end; disp(['Components: early (' num2str(tmp{1}(1)-750) '-' num2str(tmp{1}(2)-750) 'ms), late (' num2str(tmp{2}(1)-750) '-' num2str(tmp{2}(2)-750) 'ms)']);
    [~,ep,~,etstat]=ttest(n1amps{t}(1,:), n1amps{t}(3,:)); ed=calcCohensD(n1amps{t}(1,:), n1amps{t}(3,:));
    [~,lp,~,ltstat]=ttest(n2amps{t}(1,:), n2amps{t}  (3,:)); ld=calcCohensD(n2amps{t}(1,:), n2amps{t}(3,:));
    disp(['RAW EP, peak vs trough: Early comp. p = ' num2str(ep) ', t(' num2str(etstat.df) ') = ' num2str(etstat.tstat) ', d = ' num2str(ed)  ...
        '. Late comp. p = ' num2str(lp) ', t(' num2str(ltstat.df) ') = ' num2str(ltstat.tstat) ', d = ' num2str(ld)]);
    
    [~,ep,~,etstat]=ttest(n1amps{t}(2,:), n1amps{t}(4,:)); ed=calcCohensD(n1amps{t}(2,:), n1amps{t}(4,:));
    [~,lp,~,ltstat]=ttest(n2amps{t}(2,:), n2amps{t}(4,:)); ld=calcCohensD(n2amps{t}(2,:), n2amps{t}(4,:));
    disp(['RAW EP, rising vs falling: Early comp. p = ' num2str(ep) ', t(' num2str(etstat.df) ') = ' num2str(etstat.tstat) ', d = ' num2str(ed)  ...
        '. Late comp. p = ' num2str(lp) ', t(' num2str(ltstat.df) ') = ' num2str(ltstat.tstat) ', d = ' num2str(ld)]);
    
    [~,ep,~,etstat]=ttest(n1corramps{t}(1,:), n1corramps{t}(3,:)); ed=calcCohensD(n1corramps{t}(1,:), n1corramps{t}(3,:));
    [~,lp,~,ltstat]=ttest(n2corramps{t}(1,:), n2corramps{t}(3,:)); ld=calcCohensD(n2corramps{t}(1,:), n2corramps{t}(3,:));    
    disp(['ISOLATED RESPONSE, peak vs trough: Early comp. p = ' num2str(ep) ', t(' num2str(etstat.df) ') = ' num2str(etstat.tstat) ', d = ' num2str(ed)  ...
        '. Late comp. p = ' num2str(lp) ', t(' num2str(ltstat.df) ') = ' num2str(ltstat.tstat) ', d = ' num2str(ld)]);
    
    [~,ep,~,etstat]=ttest(n1corramps{t}(2,:), n1corramps{t}(4,:)); ed=calcCohensD(n1corramps{t}(2,:), n1corramps{t}(4,:));
    [~,lp,~,ltstat]=ttest(n2corramps{t}(2,:), n2corramps{t}(4,:)); ld=calcCohensD(n2corramps{t}(2,:), n2corramps{t}(4,:)); 
    disp(['ISOLATED RESPONSE, rising vs falling: Early comp. p = ' num2str(ep) ', t(' num2str(etstat.df) ') = ' num2str(etstat.tstat) ', d = ' num2str(ed)  ...
        '. Late comp. p = ' num2str(lp) ', t(' num2str(ltstat.df) ') = ' num2str(ltstat.tstat) ', d = ' num2str(ld)]);
    
    [~,ep,~, etstat]=ttest(zcirc{t}(:,1)); ed=calcCohensD(zcirc{t}(:,1));
    [~,lp,~, ltstat]=ttest(zcirc{t}(:,2)); ld=calcCohensD(zcirc{t}(:,2));
    disp(['Circular-linear corr. (z-scored): Early comp. mean = ' num2str(mean(zcirc{t}(:,1))) ', SD = ' num2str(std(zcirc{t}(:,1))) '. ' ...
        'Late = ' num2str(mean(zcirc{t}(:,2))) ', SD = ' num2str(std(zcirc{t}(:,2))) '. ']);
    disp(['Circular-linear corr. t-test: Early comp. p = ' num2str(ep) ', t(' num2str(etstat.df) ') = ' num2str(etstat.tstat) ', d = ' num2str(ed)  ...
        '. Late comp. p = ' num2str(lp) ', t(' num2str(ltstat.df) ') = ' num2str(ltstat.tstat) ', d = ' num2str(ld)]);
    disp('________________________________________________________________________________________________________');
end
end