function rMat = getConstellationPositionMatrix(Constellation, timestep)
% GETCONSTELLATIONPOSITIONMATRIX Positions of all satellites at one step.
%
%   rMat = getConstellationPositionMatrix(Constellation) initial positions
%   (.x0).
%   rMat = getConstellationPositionMatrix(Constellation, timestep) positions
%   from .xMat(timestep, 1:3).
%
%   Outputs:
%     rMat - (S,3) ECI positions [km]
    arguments
        Constellation
        timestep = []
    end
    rMat = zeros(size(Constellation, 2), 3);
    if isempty(timestep)
        for k = 1:size(Constellation, 2)
            rMat(k, :) = Constellation(k).x0(1:3)';
        end
        return
    end
    for k = 1:size(Constellation, 2)
        rMat(k, :) = Constellation(k).xMat(timestep, 1:3);
    end
end