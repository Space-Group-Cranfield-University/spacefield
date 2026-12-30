function flag = isScatteringWeak(rObs, rTrg, dirSun, A_t, SensorParameters, isCrossSection)
% ISSCATTERINGWEAK True if the target signal is below the sensor threshold.
%
%   flag = isScatteringWeak(rObs, rTrg, dirSun, D_t, SensorParameters)
%   flag = isScatteringWeak(rObs, rTrg, dirSun, A_t, SensorParameters, true)
%
%   Optical: apparent magnitude above SensorParameters.V_lim, with the phase
%   angle between the Sun direction and the target-to-observer direction.
%   Radar: computeRadarSNR below SensorParameters.minSNR.
%
%   Inputs:
%     rObs, rTrg       - (3,1) ECI positions [km]
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m]; the cross-section is D_t^2 (a
%                        square, not pi D_t^2 / 4)
%     SensorParameters - struct with sensorType and V_lim or minSNR
%     isCrossSection   - true if the fourth input is the cross-section
%                        A_t [m^2], default false
%
%   Outputs:
%     flag             - true if the target is too faint
%
%   History:
%     2026-12-30: an unknown sensorType raises an error (the output was
%     left unassigned).
%
%   See also computeApparentMagnitude, computeRadarSNR.
    arguments
        rObs
        rTrg
        dirSun
        A_t
        SensorParameters
        isCrossSection = 0
    end
    if ~isCrossSection
        D_t = A_t;
        A_t = A_t^2;
    else
        D_t = sqrt(A_t);
    end
    dr = rObs - rTrg;
    deltaR = norm( dr );
    alpha = acos( dr' * dirSun / deltaR );
    if SensorParameters.sensorType == "optical"
        V = computeApparentMagnitude( deltaR*1e3, A_t, alpha );
        flag = (V > SensorParameters.V_lim);
    elseif SensorParameters.sensorType == "radar"
        SNR = computeRadarSNR(deltaR * 1e3, D_t, SensorParameters);
        flag = (SNR < SensorParameters.minSNR);
    else
        error("spacefield:coverage:unknownSensorType", ...
            "Unknown sensorType ""%s"" (expected ""optical"" or ""radar"").", SensorParameters.sensorType);
    end
end