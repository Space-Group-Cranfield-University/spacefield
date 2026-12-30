function rSample = initializeSampleShell(Options)
% INITIALIZESAMPLESHELL Uniform random points in a spherical shell or a ring.
%
%   rSample = initializeSampleShell(Options) samples points uniformly in
%   the volume between two concentric spheres (or the area between two
%   circles), for Monte Carlo integration.
%
%   Inputs:
%     Options - struct with
%               R_1 - inner radius (0 for a full sphere)
%               R_2 - outer radius
%               N   - number of points
%               dim - "3D" (default) or "2D" (ring)
%
%   Outputs:
%     rSample - (N,3) or (N,2) Cartesian coordinates
%
%   History:
%     2026-12-30: the function line said initialiseSampleShell (file
%     name initializeSampleShell); renamed to match the file.
%
%   See also integrateMonteCarlo.
    if isfield(Options, "dim") == 0
        Options.dim = "3D";
    end

    switch strcmp(Options.dim, "2D")
        case 1
            rSample = sample2D(Options);
        otherwise
            rSample = sample3D(Options);
    end

end

function rSample = sample3D(Options)

    N = Options.N;
    R_1 = Options.R_1;
    R_2 = Options.R_2;

    dR3 = ( R_2^3 - R_1^3 );
    R13 = R_1^3;
    twoPi = 2 * pi;

    r_sph = zeros(N, 3);
    rSample = zeros(N, 3);

    for k = 1:N
        rand_r = rand();
        rand_t = rand();
        rand_p = rand();

        r_temp      = ( rand_r * dR3 + R13 )^(1/3);
        theta_temp  = 2 * asin( sqrt( rand_t ) );
        psi_temp    = twoPi * rand_p;

        r_sph(k, :) = [ r_temp, theta_temp, psi_temp ];

        rSample(k, :) = [ r_temp * sin( theta_temp ) * cos(psi_temp), ...
                        r_temp * sin( theta_temp ) * sin(psi_temp), ...
                        r_temp * cos( theta_temp ) ]; 
    end

end

function rSample = sample2D(Options)

    N = Options.N;
    R_1 = Options.R_1;
    R_2 = Options.R_2;

    dR2 = ( R_2^2 - R_1^2 );
    R12 = R_1^2;
    twoPi = 2 * pi;

    r_sph = zeros(N, 2);
    rSample = zeros(N, 2);

    for k = 1:N
        rand_r = rand();
        rand_t = rand();

        r_temp      = ( rand_r * dR2 + R12 )^(1/2);
        theta_temp  = twoPi * rand_t;

        r_sph(k, :) = [ r_temp, theta_temp ];

        rSample(k, :) = [ r_temp * cos( theta_temp ), r_temp * sin( theta_temp )]; 
    end

end