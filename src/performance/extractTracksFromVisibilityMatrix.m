function TRG = extractTracksFromVisibilityMatrix(TRG, targetVisibilityMat)
% EXTRACTTRACKSFROMVISIBILITYMATRIX Runs of consecutive visibility per target.
%
%   TRG = extractTracksFromVisibilityMatrix(TRG, visMat) stores in
%   TRG(k).track a (K,2) matrix of [first, last] step indices of every run
%   of visMat(k, :) > 0. A run still open at the end closes at the last step.
    for k = 1:size(TRG, 2)
        tPrev = 0;
        trackIndex = 1;
        TRG(k).track = [];
        for j = 1:size(targetVisibilityMat, 2)
            if targetVisibilityMat(k, j) > 0 && tPrev == 0
                TRG(k).track(trackIndex, :) = zeros(1, 2);
                TRG(k).track(trackIndex, 1) = j;
                tPrev = 1;
            end
            if targetVisibilityMat(k, j) == 0 && tPrev == 1
                TRG(k).track(trackIndex, 2) = j - 1;
                tPrev = 0;
                trackIndex = trackIndex + 1;
            end
        end
        if ~isempty(TRG(k).track) && TRG(k).track(end, 2) == 0
            TRG(k).track(trackIndex, 2) = size(targetVisibilityMat, 2);
        end
    end
end