function integralMonteCarlo = integrateMonteCarlo(rSample, ...
                            integrandFunction)
% INTEGRATEMONTECARLO Monte Carlo mean of a function over a sample.
%
%   I = integrateMonteCarlo(rSample, integrandFunction) returns the mean of
%   integrandFunction over the rows of rSample. This is the integral over
%   the sampled domain divided by its measure, if the sample is uniform.
%
%   Inputs:
%     rSample           - (nMonteCarlo, nDimensions) sample points
%     integrandFunction - handle taking a (nDimensions,1) point; its output
%                         may be an array of any fixed size
%
%   Outputs:
%     I                 - mean of the integrand
%
%   See also initializeSampleShell, estimateGeometricCoverage.
    integralMonteCarlo = 0;
    for iMonteCarlo = 1:size(rSample, 1)
        integralMonteCarlo  = integralMonteCarlo + ...
                            integrandFunction(rSample(iMonteCarlo, :)');
    end
    integralMonteCarlo = integralMonteCarlo / size(rSample, 1);

end