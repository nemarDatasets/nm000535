function [] = plotComps(plot1, plot2, sem1, sem2, comprange)
time=[-750:500]; minpatch=[]; maxpatch=[];
minpatch(1) = min(plot1([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)])-sem1([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)]));
minpatch(2) = min(plot2([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)])-sem2([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)]));
maxpatch(1) = max(plot1([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)])+sem1([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)]));
maxpatch(2) = max(plot2([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)])+sem2([comprange{1}(1):comprange{1}(2), comprange{2}(1):comprange{2}(2)]));
minpatch=min(minpatch); maxpatch=max(maxpatch);
patch([comprange{1} fliplr(comprange{1})]-750, [minpatch minpatch maxpatch maxpatch], 'b', 'FaceAlpha', 0.25,'EdgeAlpha', 0); hold on;
patch([comprange{2} fliplr(comprange{2})]-750,  [minpatch minpatch maxpatch maxpatch], 'g','FaceAlpha', 0.25,'EdgeAlpha', 0); hold on;

prepSemplot(plot1, sem1, time,0);
prepSemplot(plot2,sem2,time,0);
%for i=comprange{1}(1):comprange{1}(2)
%    currmin=min([plot1(i)-sem1(i), plot2(i)-sem2(i)]);
%    currmax=max([plot1(i)+sem1(i), plot2(i)+sem2(i)]);
%    t=plot([i i]-751, [minpatch currmin], 'b', 'LineWidth', 2); t.Color(4)=0.5;
%    t=plot([i i]-751, [maxpatch currmax], 'b', 'LineWidth', 2); t.Color(4)=0.5;
%end
%     tmp=crange{1}(1);
%     cmin=min([plot1(tmp)-sem1(tmp),plot2(tmp)-sem2(tmp)]); cmax=max([plot1(tmp)+sem1(tmp),plot2(tmp)+sem2(tmp)]);
%     a1=plot((crange{1}(1)-750)*ones(2,1), [-100 cmin], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'r');a1.Color(4)=0.5; a1.HandleVisibility='off';
%     a2=plot((crange{1}(1)-750)*ones(2,1), [cmax 100], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'r');a2.Color(4)=0.5; a2.HandleVisibility='off';
%     
%     tmp=crange{1}(2);
%     cmin=min([plot1(tmp)-sem1(tmp),plot2(tmp)-sem2(tmp)]); cmax=max([plot1(tmp)+sem1(tmp),plot2(tmp)+sem2(tmp)]);
%     b1=plot((crange{1}(2)-750-5)*ones(2,1), [-100 cmin], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'r');b1.Color(4)=0.5;b1.HandleVisibility='off';
%     b2=plot((crange{1}(2)-750-5)*ones(2,1), [cmax 100], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'r');b2.Color(4)=0.5;b2.HandleVisibility='off';
%     
%     tmp=crange{2}(1);
%     cmin=min([plot1(tmp)-sem1(tmp),plot2(tmp)-sem2(tmp)]); cmax=max([plot1(tmp)+sem1(tmp),plot2(tmp)+sem2(tmp)]);
%     c1=plot((crange{2}(1)-750+5)*ones(2,1), [-100 cmin], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'g');c1.Color(4)=0.5;c1.HandleVisibility='off';
%     c2=plot((crange{2}(1)-750+5)*ones(2,1), [cmax 100], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'g');c2.Color(4)=0.5;c2.HandleVisibility='off';
%    
%     tmp=crange{2}(2);
%     cmin=min([plot1(tmp)-sem1(tmp),plot2(tmp)-sem2(tmp)]); cmax=max([plot1(tmp)+sem1(tmp),plot2(tmp)+sem2(tmp)]);
%     d1=plot((crange{2}(2)-750)*ones(2,1), [-100 cmin], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'g');d1.Color(4)=0.5;d1.HandleVisibility='off';
%     d2=plot((crange{2}(2)-750)*ones(2,1), [cmax 100], 'LineWidth', 4, 'LineStyle', ':', 'Color', 'g');d2.Color(4)=0.5;d2.HandleVisibility='off';

end