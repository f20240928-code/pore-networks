function network = initialisePhysThermo(network)

    phys = struct();

    % Universal
    phys.R    = 8.314;
    phys.Tavg = 298;
    phys.g    = 9.81;
    % Gas
    phys.Pg = 101325;

    % Vapor properties
    phys.Mv    = 0.018;
    phys.P_sat = 3168;
    phys.diffusivity = 2.5e-5;

    % Liquid properties
    phys.sigma = 0.072;
    phys.rho_l = 1000;
    phys.mu_l  = 1e-3;

    % Contact angle
    phys.theta    = 0;
    phys.cosTheta = cos(phys.theta);

    % Kelvin constant
    phys.KelvinConst = ...
        (2 * phys.sigma * phys.Mv) / ...
        (phys.R * phys.Tavg * phys.rho_l);

    % External inputs (placeholders)
    phys.RH    = [];
    phys.u_air = [];

    % Boundary values (to be set later)
    phys.Pv_inf      = [];
    phys.Pv_boundary = [];

    network.dynamic.physThermo = phys;

end