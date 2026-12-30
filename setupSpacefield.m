function setupSpacefield()
% SETUPSPACEFIELD Add the spacefield library folders to the MATLAB path.
%
%   setupSpacefield()
%
%   Adds every library module under src/ and the shared utils/ folder
%   to the MATLAB path. src/_depr (deprecated code), examples, example
%   data, tests and verification scripts are not added. Call it once per MATLAB session, or from startup.m.
%
%   Errors with identifier spacefield:setup:missingFolder if a library
%   folder is missing (for instance after a partial download).
%
%   See also runSpacefieldTests.

    rootFolder = fileparts(mfilename("fullpath"));
    libraryFolders = [fullfile(rootFolder, "src", spacefieldModuleNames()), ...
        fullfile(rootFolder, "utils")];

    for k = 1:numel(libraryFolders)
        if ~isfolder(libraryFolders(k))
            error("spacefield:setup:missingFolder", ...
                "Library folder not found: %s", libraryFolders(k));
        end
    end

    addpath(rootFolder);
    addpath(strjoin(libraryFolders, pathsep));
end

function folderNames = spacefieldModuleNames()
% Library modules, relative to src/.
    folderNames = ["astronomy", "comms", "constellation", "coverage", ...
        "estimation", "frames", "import", "optics", "optimization", ...
        "performance", "propagation", "radar", "simulation", "tasking", ...
        "validation"];
end
