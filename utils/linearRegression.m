function [p, rsq] = linearRegression(xData, yData)
% LINEARREGRESSION Least-squares line and coefficient of determination.
%
%   [p, rsq] = linearRegression(xData, yData) fits y = p(1) x + p(2)
%   (polyfit) and returns R^2 = 1 - SS_res / SS_tot.
    p = polyfit(xData, yData, 1);
    yfit = polyval(p, xData);
    yresid = yData - yfit;
    SSresid = sum(yresid.^2);
    SStotal = sum(length(yData)-1) * var(yData);
    rsq = 1 - SSresid/SStotal;
end