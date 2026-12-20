 function [patch1]=semplot(cmean, csem, x, ccol, islog)
    curve1=cmean+csem; curve2=cmean-csem; 
    if islog, curve1(curve1<=0)=0.00001; curve2(curve2<=0)=0.00001; end
   % if isempty(ccol)
   % patch1=fill([x, fliplr(x)], [curve1, fliplr(curve2)], 'FaceAlpha', 0.2, 'EdgeColor', ccol); hold on;
   % plot(x, cmean); hold on;
   % else
    patch1=fill([x, fliplr(x)], [curve2, fliplr(curve1)], ccol, 'FaceAlpha', 0.5, 'EdgeColor', 'none'); hold on;
    plot(x, cmean, 'Color', ccol, 'LineWidth', 2); hold on;
    h=plot(x,cmean,'Color', 'k', 'LineWidth', 2); h.Color(4)=0.2;
   % end
    patch1.HandleVisibility='off';
end