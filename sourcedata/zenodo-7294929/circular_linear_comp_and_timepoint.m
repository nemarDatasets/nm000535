function [] = circular_linear_comp_and_timepoint(alldata, timepoint_r, timepoint_restr, zcirc, n1n2range, controln1n2range)
sr=1000;
for type=1:3
        if type== 1, currelecs=alldata.elecs; comprange=n1n2range;tit='hc';
        else, currelecs=alldata.controlelecs{type-1}; comprange=controln1n2range{type-1}; tit=alldata.controllabels{type-1};
        end
        
meantimepoint_r=mean(timepoint_r{type});
exclusionlength= 20; %ms, how many ms to exclude after stim due to artifact
time=[-750:500];
startidx=find(time>=0, 1) + exclusionlength*sr/1000;
[~,locs]=findpeaks(meantimepoint_r(startidx:end), 'NPeaks',2, 'MinPeakDistance', 50);
locs=locs+startidx-1;

figure(); currMean=mean(timepoint_r{type}); currSem=std(timepoint_r{type})/sqrt(length(currelecs)); time=[-750:500];
plotComps(currMean, currMean, currSem, currSem, comprange);
semplot(currMean, currSem, time, 'r', 0); title(['Circ-lin. r, stimulation: ' tit]);
hold on; xline(0);xlim([-50 300]); ylim([0 0.4]);  set(gcf, 'Position', [100 100 250 150]); box off;

figure(); currMean=mean(timepoint_restr{type}); currSem=std(timepoint_restr{type})/sqrt(length(currelecs)); time=[-750:500];
plotComps(currMean, currMean, currSem, currSem, comprange); title(['Circ-lin. r, stimulation-free: ' tit]);
semplot(currMean, currSem, time, 'r', 0); xline(0);xlim([-50 300]); ylim([0 0.4]); set(gcf, 'Position', [100 100 250 150]); box off;

figure();
for i=1:length(currelecs)
    plot([1,2], [zcirc{type}(i,1) zcirc{type}(i,2)], ':k', 'LineWidth', 1.5);hold on
end
scatter(ones(1,length(currelecs)), zcirc{type}(:,1), 50, 'b', 'filled', 'MarkerEdgeColor', 'k'); hold on;
scatter(2*ones(1,length(currelecs)), zcirc{type}(:,2), 50, 'g','filled','MarkerEdgeColor', 'k')
xlim([0.5 2.5]); xticks([1 2]);
title(['Circular linear r by component: ' tit]);
yline(0); box off; set(gcf, 'Position', [100 100 250 150]); box off;
end

