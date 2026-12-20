function [d] = calcCohensD(varargin)
if length(varargin)==1
    d= mean(varargin{1})/std(varargin{1});
elseif length(varargin)==2
    d=(mean(varargin{1})-mean(varargin{2}))/sqrt((var(varargin{1})+var(varargin{2}))/2);
else, disp('use 1 or 2 arguments'); exit();
end
end