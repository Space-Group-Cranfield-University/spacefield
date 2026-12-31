function a = buildAccelerationModel(Forces, CONST)
% BUILDACCELERATIONMODEL Function handle for the total acceleration on a target.
%
%   a = buildAccelerationModel() returns two-body + J2 + drag (B = 0.01
%   m^2/kg, NRLMSISE-00 interpolated from a table).
%   a = buildAccelerationModel(Forces, CONST) builds the model from Forces.
%
%   Inputs:
%     Forces - structure with fields
%              .Model        - string array of perturbations to add to
%                              two-body gravity: "J2", "atmospheric-drag"
%                              (other values are silently ignored)
%              .B            - ballistic coefficient [m^2/kg] (for drag)
%              .densityModel - optional, default "NRLMSIS-00-table"
%                              (see getAtmosphericDensity)
%     CONST  - constants structure
%
%   Outputs:
%     a      - function handle a(x): (6,1) ECI state [km, km/s] ->
%              (3,1) ECI acceleration [km/s^2]
%
%   See also propagateTargetPopulation, getKeplerianAcceleration.
    arguments
        Forces = struct("Model", ["J2", "atmospheric-drag"], "B", 0.01, "densityModel", "NRLMSIS-00-table")
        CONST = initializeAstronomicalConstants()
    end
    if ~isfield(Forces, "densityModel")
        Forces.densityModel = "NRLMSIS-00-table";
    end
    a = @(x) getKeplerianAcceleration(x, CONST);
    if isfield(Forces, "Model")
        for k = 1:size(Forces.Model, 2)
            if strcmp(Forces.Model(k), "J2")
                a = @(x) a(x) + getPerturbationJ2(x, CONST);
            end
            if strcmp(Forces.Model(k), "atmospheric-drag")
                a = @(x) a(x) + getPerturbationDrag(x, Forces.B, Forces.densityModel, CONST);
            end
        end
    end
end
