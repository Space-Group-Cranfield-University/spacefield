function setupSpacefield()
% SETUPSPACEFIELD Add the spacefield library folders to the MATLAB path.
%
%   setupSpacefield()
%
%   Adds every library folder under the spacefield root to the MATLAB
%   path. Examples, example data, tests and verification scripts are not
%   added. Call it once per MATLAB session, or from startup.m.
%
%   Errors with identifier spacefield:setup:missingFolder if a library
%   folder is missing (for instance after a partial download).
%
%   See also runSpacefieldTests.

    rootFolder = fileparts(mfilename("fullpath"));
    libraryFolders = fullfile(rootFolder, spacefieldLibraryFolderNames());

    for k = 1:numel(libraryFolders)
        if ~isfolder(libraryFolders(k))
            error("spacefield:setup:missingFolder", ...
                "Library folder not found: %s", libraryFolders(k));
        end
    end

    addpath(rootFolder);
    addpath(strjoin(libraryFolders, pathsep));
end

function folderNames = spacefieldLibraryFolderNames()
% Library folders, relative to the spacefield root.
    folderNames = ["astronomy", "comms", "constellation", "coverage", ...
        "estimation", "frames", "import", "optics", "optimization", ...
        "performance", "propagation", "radar", "simulation", "tasking", ...
        "utils"];
end
