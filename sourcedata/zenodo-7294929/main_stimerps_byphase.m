%calculate CCEP erps according to hc phase
clear(); close all;

outputdir='.\subject_data\'; %location of subject data files
addpath('CircStat2012a'); addpath('bosc'); addpath('utilities'); 
subjs={'subj1', 'subj2', 'subj3', 'subj4', 'subj5', 'subj6', 'subj7', 'subj8'};

indiv_preproc(outputdir, subjs, 'globalavg');
indiv_preproc(outputdir, subjs, 'bipolar');

reftype='globalavg'; %'bipolar' 

% %Create structure with all electrodes; then andomly resample stim-free trials 
% %such that their phase angle distribution matches stim trials
%alldata=create_alldata_matrix(outputdir, reftype); alldata=sham_match_alldata(alldata);
%save(['./alldata_' reftype '.mat'], 'alldata', '-v7.3');

% % OR load in the permutation of stim-free resampling used in the main (global-avg referenced) analyses
load([outputdir 'alldata_analysissample.mat']);
%% Component analysis and peak vs trough timecourse analysis (Figs. 1d, 4, 5a&e, S3)
% also computes circular-linear statistics zcirc, rhos, timepoint_r, timepoint_restr
clc();
[n1n2range, controln1n2range, n1amps, n1corramps, n2amps, n2corramps, zcirc, rhos, timepoint_r, timepoint_restr] = componentAnalysis(alldata);
%% Power spectra plots (Fig. 1c)
[freqs, hasThetaPks, eleclocs] = thetaPower(alldata);
%% Circular-linear analysis figures (Figs. 2, 5b&f)
circular_linear_comp_and_timepoint(alldata, timepoint_r, timepoint_restr, zcirc, n1n2range, controln1n2range)
%% EP visualization (Fig. 3, 5c&d&g&h)
phasebinplots(alldata, n1n2range, controln1n2range);
%% Subject variance analysis
csubjlabels={};
for i=1:length(alldata.elecs)
    tmp=strsplit(alldata.elecs{i},'_');
    csubjlabels{i}=tmp{1};
end; clear tmp;
tmp={'raw', 'corr'};
for i=1:2
    corrtype=tmp{i};
    for peak=1:2
        switch peak
            case 1
                switch corrtype
                    case 'raw', camps=n1amps{1};
                    case 'corr',camps=n1corramps{1};
                end
            case 2
                switch corrtype
                    case 'raw', camps=n2amps{1};
                    case 'corr',camps=n2corramps{1};
                end
        end
        %peak, trough
        tbl= table( ...
            [camps(1,:)'; camps(3,:)'], ... %amp
            [ones(1, length(camps(1,:))), 2*ones(1,length(camps(1,:)))]', ... %phase condition
            [csubjlabels csubjlabels]', ... %subject
            [alldata.elecs alldata.elecs]', ... %electrode
            'VariableNames', {'Amplitude', 'Phase', 'Subj', 'Elec'});
        
        withPhasemod=fitlme(tbl, 'Amplitude ~ Phase + (Phase|Subj) + (Phase|Subj:Elec) ');
        withoutPhasemod=fitlme(tbl,'Amplitude ~ 1+ (Phase|Subj)+(Phase|Subj:Elec)');
        [res, siminfo]=compare(withoutPhasemod, withPhasemod, 'CheckNesting', true) %Returns TWO-TAILED LRT sig. values
    end
end
%% validate phase estimation (fig. S1)
[estr, gtr, distmean, estmean] = validate_estimated_phase(alldata);
[~, pvalConc, ~, statsConc] = ttest(estr,gtr); concD=calcCohensD(estr,gtr);
[pvalRayleigh, zRayleigh] = circ_rtest(distmean);  
[pvalHodgesAjne, mHodgesAjne]= circ_otest(estmean);
disp(['Estimate vs. ground truth phase angle distance = ' num2str(circ_mean(distmean')*180/pi) char(176) ', SD =  ' num2str(circ_std(distmean')*180/pi) char(176)] )
disp(['Non-uniformity of angle difference (Rayleigh test): p = ' num2str(pvalRayleigh) ', z(' num2str(length(distmean)-1) ') = ' num2str(zRayleigh)]); 
disp(['Comparison of estimate vs. ground truth uniformity (t-test on MRL): p = ' num2str(pvalConc) ', t(' num2str(statsConc.df) ') = ' num2str(statsConc.tstat) ', d = ' num2str(concD)]);
disp(['Non-uniformity of estimated phase angle (Hodges-Ajne): p = ' num2str(pvalHodgesAjne) ', m(' num2str(length(distmean)-1) ') = ' num2str(mHodgesAjne)]);
%%To analyze the impact of the estimate versus ground truth bias on binned analyses (Fig S1):
%offset={}; offset{1}=distmean; offset{2}=zeros(1,9); offset{3}=zeros(1,22);
%alldata= updateForPhaseOffset(alldata,offset);
%% stimulation order analysis (fig. S2)
timecourseAnalysis(alldata, n1n2range);
%% LTC-HC phase locking (fig. S4)
[meandir_LTC, all_mrl_LTC, z_mrl_LTC] = phase_offset(alldata, outputdir,reftype);
%for analysis of rebinning by phase offset
%alldata = sham_match_alldata(updateForPhaseOffset(alldata, meandir_LTC));
%% Theta bout incidence and phase-amplitude relationship
pbouts = boutdetect(alldata);
[rEarlyBout, pEarlyBout] = corr(pbouts', zcirc{1}(:,1))
[rLateBout, pLateBout] = corr(pbouts', zcirc{1}(:,2))
%% Amygala-HC EP timing analysis
amygComponentTiming(alldata,outputdir);