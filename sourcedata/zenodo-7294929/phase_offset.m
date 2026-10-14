function [meandir_LTC, orig_mrl_LTC, z_mrl_LTC] = phase_offset(alldata, outputdir, reftype)
%Compute LTC-ROI phase lag and phase-locking value (Fig. S4)
thetarange=[3 8]; sr=1000;
[b, a] = butter(2, thetarange/(sr/2));
phasevals=cell(1,3); mrl_LTC=cell(1,3); meandir_LTC=cell(1,3); z_mrl_LTC=cell(1,3);  orig_mrl_LTC=cell(1,3);

for sub=1:length(alldata.subjs)
    disp(['Loading ' alldata.subjs{sub}]);
    load([outputdir alldata.subjs{sub} '_output_' reftype '.mat'], 'hcchans', 'controlchans', 'restrec', 'stimrestrec');
    
    for type=1:3
        switch type
            case 1, currchans= hcchans;
            case 2, try currchans= controlchans{1}; catch, currchans=[]; end
            case 3, try currchans= controlchans{2}; catch, currchans=[]; end
        end  
        if isempty(currchans), continue; end
        epochedpvs={}; epochedstimpvs=[];
        phasevals{type,sub}=[]; ctr=1;
    
        for e=1:length(currchans)
            switch type
                case 1
            if ~any(contains(alldata.elecs, [alldata.subjs{sub} '_' currchans{e}])), continue; end
                case 2
            if ~any(contains(alldata.controlelecs{1}, [alldata.subjs{sub} '_' currchans{e}])), continue; end
                case 3
            if ~any(contains(alldata.controlelecs{2}, [alldata.subjs{sub} '_' currchans{e}])), continue; end
            end  
            epochedpvs{end+1}=[];
            crest=filtfilt(b,a,restrec{type}{e});
            phasevals{type,sub}(ctr,:)=angle(hilbert(crest));
            ctr=ctr+1;
        end
        stimphasevals{type,sub}=angle(hilbert(filtfilt(b,a,stimrestrec)));
        
        %epoch restrecs
        c=1; cidx=1; eplength=500;
        while cidx <= (length(restrec{type}{1})-eplength-1)
            for e=1:length(epochedpvs)
                epochedpvs{e}(c,:)=phasevals{type,sub}(e,cidx:cidx+eplength-1);
            end
            epochedstimpvs(c,:)=stimphasevals{type,sub}(cidx:cidx+eplength-1);
            cidx=cidx+eplength; c=c+1;
        end
        
        for e=1:length(epochedpvs)
            try
                LTCphaseoffset{type,sub}(e,:)=circ_dist(phasevals{type,sub}(e,:), stimphasevals{type,sub});
            catch
                LTCphaseoffset{type,sub}(e,:)=circ_dist(phasevals{type,sub}(e,:), stimphasevals{type,sub}');
            end
            
            tmp_mrl=[];
            for c=1:size(epochedstimpvs,1)
                tmpphaseoffset=circ_dist(epochedpvs{e}(c,:), epochedstimpvs(c,:));
                tmp_mrl(c)=circ_r(tmpphaseoffset');
            end
            meandir_LTC{type}(end+1)=circ_mean(LTCphaseoffset{type,sub}(e,:)');
            mrl_LTC{type}(end+1)=mean(tmp_mrl);
            orig_mrl_LTC{type}(end+1)=circ_r(LTCphaseoffset{type,sub}(e,:)');
            permphaseoffset=[]; permmeandir=[]; permmrl_LTC=[]; permtmpmrl_LTC=[];
            for p=1:500
                cpermidx=randperm(size(epochedstimpvs,1));
                cepochedstimpvs=epochedstimpvs(cpermidx,:);
                for c=1:size(epochedstimpvs,1)
                    permphaseoffset(p,c,:)=circ_dist(epochedpvs{e}(c,:), cepochedstimpvs(c,:));
                    permtmpmrl_LTC(p,c)=circ_r(squeeze(permphaseoffset(p,c,:)));
                end
                permmrl_LTC(p)=mean(permtmpmrl_LTC(p,:));
            end
            z_mrl_LTC{type}(end+1)= (mrl_LTC{type}(end) - mean(permmrl_LTC))/std(permmrl_LTC);
        end
    end
end


figure();
colors={[0, 0.4470, 0.7410],[0.8500, 0.3250, 0.0980], [0.9290, 0.6940, 0.1250], [0.4940, 0.1840, 0.5560], [0.4660, 0.6740, 0.1880], [0.3010, 0.7450, 0.9330], [0.6350, 0.0780, 0.1840], [0, 0,0]};
for i=1:length(alldata.elecs)
   tmp=strsplit(alldata.elecs{i}, '_'); tmp=tmp{1};
   polarplot([0 meandir_LTC{1}(i)], [0 mrl_LTC{1}(i)], 'Color',colors{find(strcmp(alldata.subjs,tmp))}, 'LineWidth',2); hold on;
end
rlim([0 0.5]);
set(gcf,'Position', [100 100 300 300]);

[~, pval_z_LTC, ~, stats_z_LTC] = ttest(z_mrl_LTC{1}); z_mrl_d=calcCohensD(z_mrl_LTC{1});
[pval_LTCRayleigh, zLTCRayleigh] = circ_rtest(meandir_LTC{1});
[pval_LTCRao, URao, ~] = circ_raotest(meandir_LTC{1});
disp(['LTC-HC phase angle offset = ' num2str(circ_mean(meandir_LTC{1}')*180/pi) char(176) ', SD =  ' num2str(circ_std(meandir_LTC{1}')*180/pi) char(176)]);
disp(['Non-uniformity of phase angle offsets (Rayleigh test): p = ' num2str(pval_LTCRayleigh) ', z(' num2str(stats_z_LTC.df) ') = ' num2str(zLTCRayleigh)]);
disp(['Non-uniformity of phase angle offsets (Rao test): p = ' num2str(pval_LTCRao) ', U(' num2str(stats_z_LTC.df) ') = ' num2str(URao)]);
disp(['Mean z-scored PLV = ' num2str(mean(z_mrl_LTC{1})) ', SD = ' num2str(std(z_mrl_LTC{1}))]);
disp(['Test of phase-locking (z-scores vs 0): p = ' num2str(pval_z_LTC), ', t(' num2str(stats_z_LTC.df) ') = ' num2str(stats_z_LTC.tstat), ', d = ' num2str(z_mrl_d)]);
end