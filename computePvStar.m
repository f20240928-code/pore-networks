function network = computePvStar(network)

    % ==============================
    % Extract physics
    % ==============================
    phys = network.dynamic.physThermo;

    P_sat = phys.P_sat;
    K     = phys.KelvinConst;

    % ==============================
    % Geometry
    % ==============================
    throatRad = network.static.merged.throatRadius;
    Nt        = length(throatRad);

    % ==============================
    % Phase info
    % ==============================
    isPartial   = network.dynamic.phase.isPartial;
    isInterface = network.dynamic.phase.isInterface;

    % ==============================
    % Initialise
    % ==============================
    Pv_star = zeros(Nt,1);

    % ==============================
    % Compute ONLY where needed
    % ==============================
    for t = 1:Nt

        if isPartial(t) || isInterface(t)

            r = throatRad(t);

            if r > 0
                Pv_star(t) = P_sat * exp(-K / r);
            else
                Pv_star(t) = P_sat;  % fallback
            end

        else
            % Not used, but keep safe
            Pv_star(t) = P_sat;
        end
    end

    % ==============================
    % Store
    % ==============================
    network.dynamic.physThermo.Pv_star = Pv_star;

end