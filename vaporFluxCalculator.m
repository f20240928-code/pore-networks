function network = vaporFluxCalculator(network, dt)

    Throats = network.static.merged.Throats;
    Nt      = network.static.merged.Nt;

    Aij = network.static.merged.throatArea;
    Lij = network.static.merged.throatLength;

    phys = network.dynamic.physThermo;

    Pg   = phys.Pg;
    Mv   = phys.Mv;
    R    = phys.R;
    Tavg = phys.Tavg;
    D_v  = phys.diffusivity;

    % Velocity
    u_air = phys.u_air;

    % Latest Pv
    Pv = network.dynamic.Pv(:,end);

    % Convert to u
    u = log(max(Pg - Pv, 1e-12));

    % Base conductance
    gij = (Aij .* D_v ./ Lij) .* (Pg * Mv / (R * Tavg));

    % Phase info
    isInterface = network.dynamic.phase.isInterface;
    isVapor     = (network.dynamic.phase.throatLabel == -2);

    isVaporPath = ...
        isInterface | ...
        network.dynamic.phase.isDryLiquid | ...
        network.dynamic.phase.isPartial | ...
        isVapor;

    % =========================================
    % Velocity effect
    % =========================================
    Pe = u_air .* Lij ./ D_v;
    Pe = min(max(Pe, 0), 10);

    alpha = 0.2;

    velocityFactor = ones(Nt,1);
    velocityFactor(isInterface | isVapor) = ...
        1 + alpha * Pe(isInterface | isVapor);

    gij_eff = gij .* velocityFactor;

    % =========================================
    % Flux computation
    % =========================================
    Mdot = zeros(Nt,1);

    for t = 1:Nt

        if ~isVaporPath(t)
            continue;
        end

        i = Throats(t,1);
        j = Throats(t,2);

        Mdot(t) = -gij_eff(t) * (u(i) - u(j));

    end

    network.dynamic.vaporFlux_throat = Mdot;

    % =========================================
    % 🔥 CASCADE: Update vapor volume
    % =========================================
    network = updateVaporVolume(network, dt);

end