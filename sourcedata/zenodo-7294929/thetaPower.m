function [freqs, hasThetaPks, eleclocs] = thetaPower(alldata)
%%
eleclocs=[]; elecpks=[];
close all;
disp('Calculating PSDs...');
close all;
fs = 1000;
freqs = logspace(log10(1), log10(50), 50); sr=1000;
B={}; B_downsample=[]; B_meanpower=[]; correctedB=[];

currRecs = alldata.restrec{1}; ctit= 'HC'; clabels=alldata.elecs;
for e=1:length(currRecs)
    if size(currRecs{e},1) == 1, B{e} = abs(fft(currRecs{e}));
    else, B{e} =  abs(fft(currRecs{e}')); end
    cFreqs=(0:length(B{e})-1)*fs/length(B{e});
    freqIdx=[];
    for f=1:length(freqs)
        [~,freqIdx(end+1)] = min(abs(cFreqs-freqs(f)));
    end
    
    B_downsample(e,:) = smooth(B{e}(freqIdx),4);
    
    pv = robustfit(log10(freqs), log10(B_downsample(e,:)));
    YFIT = pv(1) + pv(2)*log10(freqs);
    B_meanpower(e,:) = 10.^(YFIT);
    correctedB(e,:)=B_downsample(e,:)-B_meanpower(e,:);
end

meanB=mean(B_downsample);
meanB_meanpower=mean(B_meanpower);
pv = robustfit(log10(freqs), log10(B_downsample(e,:)));
YFIT = pv(1) + pv(2)*log10(freqs);
meanpower = 10.^(YFIT);
correctedBmean = meanB - meanB_meanpower;


semB = std(B_downsample-B_meanpower)./sqrt(length(B));

uncorrSem = std(B_downsample)./sqrt(length(B));
figure(); semplot(meanB, uncorrSem, freqs, 'r', 1); xlim([0 50]);
hold on; plot(freqs,meanB_meanpower, 'k', 'LineWidth',2); xline(3); xline(8);
set(gca,'XScale', 'log');   set(gca,'YScale', 'log'); box off;box off;
xticks([1  3 4 5 6 7 8  15 25  50]);
yticks([10^4 10^5 10^6]); %yticklabels({'4', '5', '6'});
set(gcf,'Position', [100 100 400 300]);
%saveas(gcf, ['.\' ctit '_thetapow_and_1f.png']);

figure(); semplot(correctedBmean, semB, freqs, 'r', 0); xlim([0 50]);
yline(0, ':'); xline(3); xline(8);
[pks, locs] = findpeaks(correctedBmean, 'MinPeakHeight', 0);

%determine which peaks are sig. above baseline across elecs
correctedPerElec=B_downsample-B_meanpower;
for i=1:length(locs)
    currvals=correctedPerElec(:,locs(i));
    [~, p(i), ~, tstats(i)] = ttest(currvals);
end
siglocs= locs(find(p<0.05));
sigfreqs = freqs(locs(find(p<0.05)))

%scatter(freqs(locs), pks, 'b', 'filled');
scatter(freqs(siglocs), pks(find(p<0.05)), 'k', 'filled');
set(gca,'XScale', 'log'); box off;
xticks([1  3 4 5 6 7 8  15 25 50]);
yticks((-6*10^4):(1*10^4):(6*10^4));
set(gcf,'Position', [100 100 400 300]);
ylim([-6e4, 6e4]);
%saveas(gcf, ['.\' ctit '_thetapow_corrected.png']);

for e=1:length(currRecs)
    csub= strsplit(clabels{e}, '_'); csubnum=strsplit(csub{1}, 'subj');
    [elecpks{e}, eleclocs{e}] = findpeaks(correctedB(e,:), 'MinPeakHeight', 0);
end

%are narrowband theta peaks in individual electrodes?
hasThetaPks=[];
for e=1:length(elecpks{1})
    crelecfreqs= freqs(eleclocs{e});
    if~isempty(find(crelecfreqs(find(crelecfreqs>3))<8))
        hasThetaPks(e) = 1;
    else, hasThetaPks(e)= 0;
    end
end
end
