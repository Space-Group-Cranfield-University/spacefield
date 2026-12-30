function DeclinationData = importDeclinationData(fileName, importDirectory)
% IMPORTDECLINATIONDATA Import an ESA MASTER declination distribution (objects > 10 cm).
%
%   DeclinationData = importDeclinationData(fileName, importDirectory) reads
%   <importDirectory>/<fileName>.txt (tab or space separated).
%
%   Outputs:
%     DeclinationData - table with declination [deg] and objectDensity
%
%   History:
%     2026-12-30: path built with fullfile (was Windows-only "\").
%     2026-12-30: reads from line 1; the MASTER files have no header,
%     so the first bin was dropped (altitude 407 km: 0.2 % of objects;
%     declination -87.5 deg: 1.7 %; size 0.106 m: 7.6 %).
%
%   See also sampleTargetPopulationFromDistribution, importAltitudeData.
    opts = delimitedTextImportOptions("NumVariables", 19);
    
    % Specify range and delimiter
    opts.DataLines = [1, Inf];
    opts.Delimiter = ["\t", " "];
    
    % Specify column names and types
    opts.VariableNames = ["Var1", "declination", "x0", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9", "x10", "x11", "x12", "x13", "objectDensity", "x14", "x15"];
    opts.SelectedVariableNames = ["declination", "objectDensity"];
    opts.VariableTypes = ["string", "double", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "double", "string", "string"];
    
    % Specify file level properties
    opts.ExtraColumnsRule = "ignore";
    opts.EmptyLineRule = "read";
    opts.ConsecutiveDelimitersRule = "join";
    
    % Specify variable properties
    opts = setvaropts(opts, ["Var1", "x0", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9", "x10", "x11", "x12", "x13", "x14", "x15"], "WhitespaceRule", "preserve");
    opts = setvaropts(opts, ["Var1", "x0", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9", "x10", "x11", "x12", "x13", "x14", "x15"], "EmptyFieldRule", "auto");
    
    % Import the data
    DeclinationData = readtable(fullfile(importDirectory, fileName + ".txt"), opts);
    
    
    %% Clear temporary variables
    clear opts
end