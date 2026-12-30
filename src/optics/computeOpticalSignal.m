function S = computeOpticalSignal(P_t, tau, Q, CONST)
% COMPUTEOPTICALSIGNAL Photo-electrons collected during one exposure.
%
%   S = computeOpticalSignal(P_t, tau) uses getStandardCamera().Q.
%   S = computeOpticalSignal(P_t, tau, Q, CONST)
%
%   S = P_t tau Q / (h nu), with nu the mean visible frequency.
%
%   Inputs:
%     P_t   - power received at the aperture [W]
%     tau   - exposure time [s]
%     Q     - quantum efficiency
%     CONST - constants (H_PLANCK, NI_VISIBLE)
%
%   Outputs:
%     S     - signal [electrons]
%
%   See also computeTransmittedPower, computeOpticalSNR.
    arguments
        P_t
        tau
        Q = getStandardCamera().Q
        CONST = initializeAstronomicalConstants()
    end
    h = CONST.H_PLANCK;
    ni = CONST.NI_VISIBLE;
    S = P_t * tau * Q / ( h * ni );
end