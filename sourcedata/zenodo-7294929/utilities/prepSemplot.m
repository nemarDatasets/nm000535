 function [patch1]=prepSemplot(cmean, csem, x, islog)
    curve1=cmean+csem; curve2=cmean-csem; 
    if islog, curve1(curve1<=0)=0.00001; curve2(curve2<=0)=0.00001; end
    patch1=fill([x, fliplr(x)], [curve2, fliplr(curve1)], 'w', 'FaceAlpha', 1, 'EdgeColor', 'none'); hold on;
    patch1.HandleVisibility='off';
end