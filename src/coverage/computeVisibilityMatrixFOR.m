function V = computeVisibilityMatrixFOR(rTrgMat, rObsMat, dirSun, D_t, SensorParameters)
% COMPUTEVISIBILITYMATRIXFOR Field-of-regard visibility of many targets from many observers.
%
%   V = computeVisibilityMatrixFOR(rTrgMat, rObsMat, dirSun, D_t)
%   V = computeVisibilityMatrixFOR(rTrgMat, rObsMat, dirSun, D_t, SensorParameters)
%
%   Array version of isTargetVisibleToObserver_FOR: V(i, k) is true when
%   target i is visible to observer k. Same conditions and formulas: target
%   not eclipsed (optical), line of sight above the Earth limb plus alpha_e,
%   outside the Sun exclusion cone alpha_s unless the observer is eclipsed
%   (optical), and signal above the threshold (magnitude V_lim or radar
%   minSNR).
%
%   Inputs:
%     rTrgMat          - (N,3) target ECI positions [km]
%     rObsMat          - (S,3) observer ECI positions [km]
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m], scalar or (N,1); cross-section D_t^2
%     SensorParameters - struct (getReducedSensorParameters or
%                        getStandardRadar), same for all observers
%
%   Outputs:
%     V                - (N,S) logical
%
%   Notes:
%     Added 2026-12-30 for estimateGeometricCoverage, where
%     the scalar version was called about 1e5 times per evaluation. The
%     scalar functions remain the reference: CoverageTest checks that both
%     give identical results.
%
%   See also isTargetVisibleToObserver_FOR, estimateGeometricCoverage.
    arguments
        rTrgMat (:,3) double
        rObsMat (:,3) double
        dirSun (3,1) double
        D_t (:,1) double
        SensorParameters (1,1) struct = getReducedSensorParameters()
    end
    SP = SensorParameters;
    nTrg = size(rTrgMat, 1);
    isOptical = SP.sensorType == "optical";
    if ~isOptical && SP.sensorType ~= "radar"
        error("spacefield:coverage:unknownSensorType", ...
            "Unknown sensorType ""%s"" (expected ""optical"" or ""radar"").", SP.sensorType);
    end
    if isscalar(D_t)
        D_t = D_t * ones(nTrg, 1);
    end
    A_t = D_t.^2;
    if isOptical
        % isEclipsed(rTrg, dirSun, R_H), all targets at once
        behind = rTrgMat * dirSun;
        inShadow = (behind < 0) & (behind.^2 - vecnorm(rTrgMat, 2, 2).^2 + SP.R_H^2 > 0);
        notEclipsed = ~inShadow;
        TRG_DATA = getStandardTargetReflectivityData();
    else
        notEclipsed = true(nTrg, 1);
    end
    V = false(nTrg, size(rObsMat, 1));
    for k = 1:size(rObsMat, 1)
        rObs = rObsMat(k, :)';
        rObsNorm = norm(rObs);
        dr = rObs' - rTrgMat;                  % target -> observer, as in isAboveTheHorizon
        drNorm = vecnorm(dr, 2, 2);
        % isAboveTheHorizon(rObs, rTrg, alpha_e, R_H)
        thetaEarth = asin(SP.R_H / rObsNorm);
        targetAngle = acos(dr * rObs ./ (rObsNorm * drNorm));
        visible = notEclipsed & (targetAngle - thetaEarth - SP.alpha_e > 0);
        if isOptical
            % isSunExcluded(rObs, rTrg, dirSun, alpha_s)
            if ~isEclipsed(rObs, dirSun)
                sunAngle = acos(-dr * dirSun ./ drNorm);
                visible = visible & (sunAngle - SP.alpha_s > 0);
            end
            % isScatteringWeak: phase angle between Sun and target -> observer
            phaseAngle = acos(dr * dirSun ./ drNorm);
            magnitude = computeApparentMagnitude(drNorm * 1e3, A_t, phaseAngle, TRG_DATA);
            visible = visible & ~(magnitude > SP.V_lim);
        else
            snr = computeRadarSNR(drNorm * 1e3, D_t, SP);
            visible = visible & ~(snr < SP.minSNR);
        end
        V(:, k) = visible;
    end
end
