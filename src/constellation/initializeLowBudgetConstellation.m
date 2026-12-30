function Constellation = initializeLowBudgetConstellation(Parameters, Constants)
% INITIALIZELOWBUDGETCONSTELLATION Walker-like constellation with fewer satellites per plane.
%
%   Constellation = initializeLowBudgetConstellation(Parameters, Constants)
%
%   Inputs:
%     Parameters - struct with nOrb (planes), nSatOrb (satellites per plane
%                  of the equivalent Walker constellation), nSatOrbActual
%                  (satellites actually flown per plane), h [km], in, raan
%                  (first plane) and dtheta (phase between planes) [rad]
%     Constants  - constants (R_E, MU_E); required
%
%   Outputs:
%     Constellation - (1, nOrb nSatOrbActual) structs with a, e = 1e-6, in,
%                     raan, aop, v, kep and x0 (ECI)
%
%   Known issues:
%     Not called anywhere; no .T or .SensorParameters (unlike
%     initializeWalkerConstellation); the anomaly uses the global satellite
%     index. Candidate for src/_depr (user decision).
%
%   See also initializeWalkerConstellation.
    nOrb = Parameters.nOrb;
    nSatOrb = Parameters.nSatOrb;
    h = Parameters.h;
    in = Parameters.in;
    firstRaan = Parameters.raan;
    dtheta = Parameters.dtheta;
    nSatOrbActual = Parameters.nSatOrbActual;
    
    % Initialise structure
    N_t = nSatOrbActual*nOrb;
    Constellation = struct('a', cell(1, N_t), 'e', cell(1, N_t),'in', cell(1, N_t),...
        'raan',cell(1, N_t),'aop', cell(1, N_t),'v', cell(1, N_t),...
        'kep',cell(1, N_t),'x0', cell(1, N_t));

    % Initialise Constellation
    for j = 1:nOrb
        raan = firstRaan + 2*pi/nOrb*(j-1);
        N = (j-1)*nSatOrbActual;
        for k = 1:nSatOrbActual
            Constellation(k+N).a = Constants.R_E + h;
            Constellation(k+N).e = 1e-6;
            Constellation(k+N).in = in;
            Constellation(k+N).raan = raan;
            Constellation(k+N).aop = 0;
            Constellation(k+N).v = (N + k - 1) * 2*pi/nSatOrb + (j-1) * dtheta;
            while Constellation(k+N).v >+ 2*pi
                Constellation(k+N).v = Constellation(k+N).v - 2*pi;
            end
            Constellation(k+N).kep  = [Constellation(k+N).a Constellation(k+N).e ...
                                    Constellation(k+N).in Constellation(k+N).raan ...
                                    Constellation(k+N).aop Constellation(k+N).v]';
            Constellation(k+N).x0 = convertKepToCart(Constellation(k+N).kep, Constants.MU_E);
        end
    end
end