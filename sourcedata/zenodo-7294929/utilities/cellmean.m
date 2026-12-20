function [cmean]=cellmean(cells)
    cells=cells(~cellfun('isempty',cells));    
sum=zeros(size(cells{1})); 
    for i=1:length(cells), sum=sum+cells{i}; end
    cmean=sum./length(cells);
end
