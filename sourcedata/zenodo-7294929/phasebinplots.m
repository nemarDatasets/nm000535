function [] = phasebinplots(alldata, crange, controlcrange)
time=[-750:500];
alldata.correctederps={}; alldata.overallmeanerps={}; alldata.overallmeanrest={};
alldata.controlcorrectederps={}; alldata.controloverallmeanerps={}; alldata.controloverallmeanrest={};
for type=1:1+length(alldata.controllabels)
    switch type
        case 1
            crange=crange;
            meanerps=alldata.mean_erps_sorted; meanrest=alldata.mean_rest_sorted; tit='HC';
            for n=1:4
                for e=1:size(meanerps,1)
                    alldata.correctederps{e,n}=meanerps{e,n}-meanrest{e,n};
                end
            end
            tit='HC';
            for n=1:4, alldata.overallmeanerps{n}=cellmean(meanerps(:,n)); alldata.overallmeanrest{n}=cellmean(meanrest(:,n)); end        
            correctederps=alldata.correctederps; overallmeanerps=alldata.overallmeanerps; overallmeanrest=alldata.overallmeanrest;
        otherwise
            crange=controlcrange{type-1};
            meanerps=alldata.controlmean_erps_sorted{type-1}; meanrest=alldata.controlmean_rest_sorted{type-1};tit=alldata.controllabels{type-1};
            for n=1:4
                for e=1:size(meanerps,1), alldata.controlcorrectederps{type-1}{e,n}=meanerps{e,n}-meanrest{e,n}; end
            end
            tit=alldata.controllabels{type-1};
            for n=1:4, alldata.controloverallmeanerps{type-1}{n}=cellmean(meanerps(:,n));  alldata.controloverallmeanrest{type-1}{n}=cellmean(meanrest(:,n)); end
            correctederps=alldata.controlcorrectederps{type-1}; overallmeanerps=alldata.controloverallmeanerps{type-1}; overallmeanrest=alldata.controloverallmeanrest{type-1};
    end
    if type == 1, yl= [-50 50]; elseif type==2, yl=[-50 50]; elseif type==3, yl=[-70 70]; end
    for n=1:4
        csem_overallerps{n} = std(cell2mat(meanerps(:,n)')')/sqrt(size(meanerps,1)); csem_overallrest{n} = std(cell2mat(meanrest(:,n)')')/sqrt(size(meanerps,1));
        csem_corrected{n}=std(cell2mat(meanerps(:,n)')'-cell2mat(meanrest(:,n)')')/sqrt(size(meanerps,1));
    end
    cols={[0 0 0]; [0.9290 0.6940 0.1250]; [102 0 204]/255; [1 0 1] };
    
    %sham vs stim
    figure(); hold on; plotComps(overallmeanerps{1}', overallmeanrest{1}',  csem_overallerps{1},  csem_overallrest{1}, crange);

    semplot(overallmeanerps{1}', csem_overallerps{1}, time, cols{1},0); hold on; ylim(yl);  xlim([-100 500]);
    semplot(overallmeanrest{1}', csem_overallrest{1}, time, 'r',0); %legend({'Stim', 'Sham'});
    axis ij; set(gcf,'Position', [100 100 300 200]); box off;
    saveas(gcf,  [tit '_peakvs_sham.png']);
    
    figure(); hold on; plotComps(overallmeanerps{3}', overallmeanrest{3}',  csem_overallerps{3},  csem_overallrest{3}, crange);

    semplot(overallmeanerps{3}', csem_overallerps{3}, time, cols{3},0); hold on; ylim(yl);  xlim([-100 500]);
    semplot(overallmeanrest{3}', csem_overallrest{3}, time, 'r',0);%legend({'Stim', 'Sham'});
    axis ij;set(gcf,'Position', [100 100 300 200]);box off;
    saveas(gcf,  [tit '_troughvs_sham.png']);
   
    figure(); hold on; plotComps(overallmeanerps{2}', overallmeanrest{2}',  csem_overallerps{2},  csem_overallrest{2}, crange);
    semplot(overallmeanerps{2}', csem_overallerps{2}, time, cols{2},0); hold on; ylim(yl);  xlim([-100 500]);
    semplot(overallmeanrest{2}', csem_overallrest{2}, time, 'r',0); %legend({'Stim', 'Sham'});
    axis ij; set(gcf,'Position', [100 100 300 200]);box off;
    saveas(gcf,  [tit '_fallingvs_sham.png']);
    
    figure(); hold on; plotComps(overallmeanerps{4}', overallmeanrest{4}',  csem_overallerps{4},  csem_overallrest{4}, crange);
    semplot(overallmeanerps{4}', csem_overallerps{4}, time, cols{4},0); hold on; ylim(yl);  xlim([-100 500]);
    semplot(overallmeanrest{4}', csem_overallrest{4}, time, 'r',0);box off;%legend({'Stim', 'Sham'});
    axis ij;set(gcf,'Position', [100 100 300 200]);
    saveas(gcf,  [tit '_risingvs_sham.png']);
    
    %peak vs trough plots 
    figure(); hold on;
    plotComps(overallmeanerps{1}', overallmeanerps{3}',  csem_overallerps{1},  csem_overallerps{3}, crange);
    for n=[1 3]
        semplot(overallmeanerps{n}', csem_overallerps{n}, time, cols{n}, 0); hold on;
        ylim(yl);
        xlim([-100 500]);
    end
    axis ij;set(gcf,'Position', [100 100 300 200]);box off;
    saveas(gcf,  [tit '_peakvstrough_raw.png']);
   
    figure();hold on;
    plotComps(cellmean(correctederps(:,1))', cellmean(correctederps(:,3))',  csem_corrected{1}, csem_corrected{3}, crange);
    for n=[1 3]
        semplot(cellmean(correctederps(:,n))', csem_corrected{n}, time, cols{n}, 0); hold on; ylim(yl);  xlim([-100 500]);
    end
    axis ij;set(gcf,'Position', [100 100 300 200]);box off;
        saveas(gcf,  [tit '_peakvstrough_corr.png']);

    %rising vs falling
    figure(); hold on;
    plotComps(cellmean(correctederps(:,2))', cellmean(correctederps(:,4))',  csem_corrected{2}, csem_corrected{4}, crange);
    for n=[2 4]
        semplot(cellmean(correctederps(:,n))', csem_corrected{n}, time, cols{n}, 0); hold on; ylim(yl);  xlim([-100 500]);
    end
    axis ij;set(gcf,'Position', [100 100 300 200]);box off;
            saveas(gcf,  [tit 'fallingvsrising_raw.png']);

    figure(); hold on;
    plotComps(overallmeanerps{2}', overallmeanerps{4}',  csem_overallerps{2},  csem_overallerps{4}, crange);
    for n=[2 4]
        semplot(overallmeanerps{n}', csem_overallerps{n}, time, cols{n}, 0); hold on; ylim(yl);  xlim([-100 500]);
    end
    axis ij; set(gcf,'Position', [100 100 300 200]);box off;
                saveas(gcf,  [tit 'fallingvsrising_corr.png']);

end
end

