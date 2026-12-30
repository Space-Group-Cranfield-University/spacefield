function [TRG, nTrack, trackLength, tbt, nTrackVec, trackLengthVec, tbtVec, ...
    allTrackLengths, allTbts] = ...
            computeTrackQualityMetrics(TRG, targetVisibilityMat, deltaT)
% COMPUTETRACKQUALITYMETRICS Number, length and spacing of tracks.
%
%   [TRG, nTrack, trackLength, tbt, nTrackVec, trackLengthVec, tbtVec, allTrackLengths, allTbts] =
%       computeTrackQualityMetrics(TRG, visMat, deltaT)
%   extracts the tracks of every target and returns the mean number of
%   tracks, mean track length and mean time between tracks, per target and
%   overall, plus all individual lengths and gaps.
%
%   Outputs (times in seconds):
%     nTrack          - floor of the mean number of tracks per target
%     trackLength     - mean track length [s]
%     tbt             - mean time between tracks [s]
%     nTrackVec       - (1,M) tracks per target
%     trackLengthVec  - (1,M) mean track length per target [steps]
%     tbtVec          - (1,M) mean gap per target [steps]
%     allTrackLengths - (K,1) [s]
%     allTbts         - (K',1) [s]
%
%   Notes:
%     Track length = (last - first) * deltaT, so a one-sample track has
%     length 0. trackLengthVec and tbtVec are in steps, not seconds.
    TRG = extractTracksFromVisibilityMatrix(TRG, targetVisibilityMat);
    allTrackLengths = [];
    allTbts = [];
    for k = 1:size(TRG, 2)
        nTrackVec(k) = size(TRG(k).track, 1);
        currentTrackLength = 0;
        current_tbt = 0;
        for j = 1:nTrackVec(k)
            currentTrackLength(j) = ...
                TRG(k).track(j, 2) - TRG(k).track(j, 1);
            allTrackLengths = [allTrackLengths; currentTrackLength(j)];
            if j ~= nTrackVec(k)
                current_tbt(j) = TRG(k).track(j+1, 1) - TRG(k).track(j, 2);
                allTbts = [allTbts; current_tbt(j)];
            end
        end
        trackLengthVec(k) = mean(currentTrackLength);
        tbtVec(k) = mean(current_tbt);
    end
    nTrack = floor(mean(nTrackVec));
    allTbts = allTbts * deltaT;
    allTrackLengths = allTrackLengths * deltaT;
    trackLength = mean(trackLengthVec) * deltaT;
    tbt = mean(tbtVec) * deltaT;
end