function AltitudeData = importAltitudeData(fileName, importDirectory)
% IMPORTALTITUDEDATA Import an ESA MASTER altitude distribution (objects > 10 cm).
%
%   AltitudeData = importAltitudeData(fileName, importDirectory) reads
%   <importDirectory>/<fileName>.txt.
%
%   Outputs:
%     AltitudeData - table with altitude [km] and objectDensity (column 16)
%
%   History:
%     2026-12-30: path built with fullfile (was Windows-only "\").
%     2026-12-30: reads from line 1; the MASTER files have no header,
%     so the first bin was dropped (altitude 407 km: 0.2 % of objects;
%     declination -87.5 deg: 1.7 %; size 0.106 m: 7.6 %).
%
%   See also sampleTargetPopulationFromDistribution, importDeclinationData,
%   importSizeData.
    opts = delimitedTextImportOptions("NumVariables", 20);
    
    % Specify range and delimiter
    opts.DataLines = [1, Inf];
    opts.Delimiter = " ";
    
    % Specify column names and types
    opts.VariableNames = ["altitude", "Var2", "Var3", "Var4", "Var5", "Var6", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "objectDensity", "Var17", "Var18", "Var19", "Var20"];
    opts.SelectedVariableNames = ["altitude", "objectDensity"];
    opts.VariableTypes = ["double", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "string", "double", "string", "string", "string", "string"];
    
    % Specify file level properties
    opts.ExtraColumnsRule = "ignore";
    opts.EmptyLineRule = "read";
    opts.ConsecutiveDelimitersRule = "join";
    opts.LeadingDelimitersRule = "ignore";
    
    % Specify variable properties
    opts = setvaropts(opts, ["Var2", "Var3", "Var4", "Var5", "Var6", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var17", "Var18", "Var19", "Var20"], "WhitespaceRule", "preserve");
    opts = setvaropts(opts, ["Var2", "Var3", "Var4", "Var5", "Var6", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var17", "Var18", "Var19", "Var20"], "EmptyFieldRule", "auto");
    opts = setvaropts(opts, "altitude", "TrimNonNumeric", true);
    opts = setvaropts(opts, "altitude", "ThousandsSeparator", ",");
    
    % Import the data
    AltitudeData = readtable(fullfile(importDirectory, fileName + ".txt"), opts);
    
    
    %% Clear temporary variables
    clear opts

end