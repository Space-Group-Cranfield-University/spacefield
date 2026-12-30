function [AltitudeData, DeclinationData, SizeData] = loadMasterDistributions(fileNames, dataFolder)
% LOADMASTERDISTRIBUTIONS ESA MASTER altitude, declination and size tables, read once.
%
%   [AltitudeData, DeclinationData, SizeData] = loadMasterDistributions(fileNames, dataFolder)
%   returns importAltitudeData(fileNames(1)), importDeclinationData(fileNames(2))
%   and importSizeData(fileNames(3)) from dataFolder. The tables are kept in
%   memory (per MATLAB process, so per parallel worker) and read again only
%   when a file name, size or modification time changes.
%
%   Inputs:
%     fileNames  - (1,3) string, file names without ".txt"
%     dataFolder - folder of the files
%
%   Outputs:
%     AltitudeData, DeclinationData, SizeData - tables as returned by the
%                                               import functions
%
%   Notes:
%     Added 2026-12-30: reading the three files took about
%     0.66 s of a 1.66 s coverage evaluation. Results are unchanged: the
%     random sampling still happens at every call of
%     sampleTargetPopulationFromDistribution. clear loadMasterDistributions
%     empties the cache.
%
%   See also sampleTargetPopulationFromDistribution, importAltitudeData.
    arguments
        fileNames (1,3) string
        dataFolder (1,1) string
    end
    persistent cache
    if isempty(cache)
        cache = containers.Map("KeyType", "char", "ValueType", "any");
    end
    key = dataFolder;
    for k = 1:3
        info = dir(fullfile(dataFolder, fileNames(k) + ".txt"));
        if isempty(info)
            error("spacefield:import:fileNotFound", "MASTER file not found: %s", ...
                fullfile(dataFolder, fileNames(k) + ".txt"));
        end
        key = key + "|" + fileNames(k) + "|" + info.bytes + "|" + string(info.datenum);
    end
    key = char(key);
    if ~isKey(cache, key)
        cache(key) = {importAltitudeData(fileNames(1), dataFolder), ...
            importDeclinationData(fileNames(2), dataFolder), importSizeData(fileNames(3), dataFolder)};
    end
    tables = cache(key);
    [AltitudeData, DeclinationData, SizeData] = tables{:};
end
