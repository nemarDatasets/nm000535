function [] = timecourseAnalysis(alldata, n1n2range)
quart_angles={};
quartn1amps={}; quartn2amps={};
for elec = 1:length(alldata.elecs)
    currn1amps=[]; currn2amps=[];
    for trial=1:length(alldata.erpangles{elec})
       try
        currn1amps(trial)= mean(alldata.erps{elec}{trial}(n1n2range{1}(1):n1n2range{1}(2)));
        currn2amps(trial)=mean(alldata.erps{elec}{trial}(n1n2range{2}(1):n1n2range{2}(2)));
       catch
       end
    end
    curr_erpangles = cell2mat(alldata.erpangles{elec});
    curr_erps = alldata.erps{elec}; curr_erps= curr_erps(~cellfun('isempty',curr_erps));
    
    num_eps=length(curr_erpangles); quartNumTrials = round(num_eps/4);
    for q=1:4
        try
            crange=(1+(q-1)*quartNumTrials):(q*quartNumTrials);
            quartn1amps{elec,q} = currn1amps(crange);
            quartn2amps{elec,q} = currn2amps(crange);
            quart_angles{elec,q} = curr_erpangles(crange);
        catch
            quartn1amps{elec,q} = currn1amps((1+(q-1)*quartNumTrials):end);
            quartn2amps{elec,q} = currn2amps((1+(q-1)*quartNumTrials):end);
            quart_angles{elec,q} = curr_erpangles((1+(q-1)*quartNumTrials):end);
        end
        [p(elec,q), quart_raoU(elec,q), quart_raoU_crit(elec,q)] = circ_raotest(quart_angles{elec,q}');
    end    
end

%% stim onset phase by order in session
t=table([1:23]', quart_raoU(:,1), quart_raoU(:,2), quart_raoU(:,3), quart_raoU(:,4), 'VariableNames', {'electrode', 'quart1', 'quart2', 'quart3', 'quart4'});
Meas= table([1 2 3 4]', 'VariableNames', {'quartiles'})
rm = fitrm(t, 'quart1-quart4~electrode', 'WithinDesign', Meas);
anovatabl_stimphase = ranova(rm)

colors={[0, 0.4470, 0.7410],[0.8500, 0.3250, 0.0980], [0.9290, 0.6940, 0.1250], [0.4940, 0.1840, 0.5560], [0.4660, 0.6740, 0.1880], [0.3010, 0.7450, 0.9330], [0.6350, 0.0780, 0.1840], [0, 0,0]};
   
figure(); 

    for e=1:length(quart_raoU)
        tmp=strsplit(alldata.elecs{e},'_'); s=find(strcmp(alldata.subjs, tmp{1}));
        for q=1:4
            scatter(q, quart_raoU(e,q), 20, colors{s}, 'filled'); hold on;
        end
        plot(1:4, quart_raoU(e,:), 'color', colors{s}, 'LineWidth', 2);
    end
xlim([0 5]); xticks([1 2 3 4]); xlabel('Stim. order quartile');
ylabel('Rao spacing metric')
box off; set(gcf,'Position', [100 100 300 200]);
saveas(gcf,'D:\Desktop\quartileRao.png');

meandir=[]; idx=[];
for e=1:length(quart_raoU)
    for q=1:4
        meandir(end+1)=circ_mean(quart_angles{e,q}');
        idx(end+1)=q;
        meandir_sort(e,q) = circ_mean(quart_angles{e,q}');
    end
end

figure();
for q=1:4
    subplot(1,4,q); 
    for e=1:length(quart_raoU)
        polarplot([0, meandir_sort(e,q)],[0, 1], 'LineWidth',2); hold on;
    end 
    rlim([0 1]); rticks([]);
    title(['Quartile ' num2str(q)]);
end
box off;

%% evoked component amplitude by order in session
for e = 1:length(quartn1amps)
    for q=1:4
        meanampn1_sort(e,q) = mean(quartn1amps{e,q});
        meanampn2_sort(e,q) = mean(quartn2amps{e,q});
    end
end

figure(); 
for e=1:length(quartn1amps)
        tmp=strsplit(alldata.elecs{e},'_'); s=find(strcmp(alldata.subjs, tmp{1}));
        for q=1:4, scatter(q, meanampn1_sort(e,q), 20, colors{s}, 'filled'); hold on; end
        plot(1:4, meanampn1_sort(e,:), 'color', colors{s}, 'LineWidth', 2);
end
xlim([0 5]); xticks([1 2 3 4]); xlabel('Stim. order quartile');
ylabel('uV'); ylim([-150 150]); set(gca, 'YDir', 'reverse');
box off; set(gcf,'Position', [100 100 300 200]);
t=table([1:23]', meanampn1_sort(:,1), meanampn1_sort(:,2), meanampn1_sort(:,3), meanampn1_sort(:,4), 'VariableNames', {'electrode', 'quart1', 'quart2', 'quart3', 'quart4'});
Meas= table([1 2 3 4]', 'VariableNames', {'quartiles'});
rm = fitrm(t, 'quart1-quart4~electrode', 'WithinDesign', Meas);
anovatabln1amp = ranova(rm)

figure(); 
for e=1:length(quartn1amps)
        tmp=strsplit(alldata.elecs{e},'_'); s=find(strcmp(alldata.subjs, tmp{1}));
        for q=1:4, scatter(q, meanampn2_sort(e,q), 20, colors{s}, 'filled'); hold on; end
        plot(1:4, meanampn2_sort(e,:), 'color', colors{s}, 'LineWidth', 2);
end
xlim([0 5]); xticks([1 2 3 4]); xlabel('Stim. order quartile');
ylabel('uV'); ylim([-150 150]); set(gca, 'YDir', 'reverse');
box off; set(gcf,'Position', [100 100 300 200]);
t=table([1:23]', meanampn2_sort(:,1), meanampn2_sort(:,2), meanampn2_sort(:,3), meanampn2_sort(:,4), 'VariableNames', {'electrode', 'quart1', 'quart2', 'quart3', 'quart4'});
Meas= table([1 2 3 4]', 'VariableNames', {'quartiles'});
rm = fitrm(t, 'quart1-quart4~electrode', 'WithinDesign', Meas);
ranovatabln2amp = ranova(rm)
end
