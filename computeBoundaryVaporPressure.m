function Pv_inf = computeBoundaryVaporPressure(network)

    % =====================================
    % Extract Physical Parameters
    % =====================================
    phys = network.dynamic.physThermo;

    RH   = phys.RH;
    Psat = phys.P_sat;
    Pg   = phys.Pg;

    % =====================================
    % 1. Boundary vapor pressure
    % =====================================
    Pv_inf = RH * Psat;

    % =====================================
    % 2. Safety bounds
    % =====================================
    Pv_inf = min(Pv_inf, 0.95 * Pg);
    Pv_inf = max(Pv_inf, 0);

end