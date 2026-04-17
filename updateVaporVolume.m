function network = updateVaporVolume(network, dt)

    Throats = network.static.merged.Throats;
    Nt      = network.static.merged.Nt;
    Np      = network.static.merged.Np;

    Mdot = network.dynamic.vaporFlux_throat;

    % Current vapor volume
    Vv = network.dynamic.poreVaporVolume;

    % Initialise change
    dV = zeros(Np,1);

    % ===============================
    % ACCUMULATE FLUXES
    % ===============================
    for t = 1:Nt

        flux = Mdot(t);

        if flux == 0
            continue;
        end

        i = Throats(t,1);
        j = Throats(t,2);

        % flow from i → j if flux > 0
        dV(i) = dV(i) - flux;
        dV(j) = dV(j) + flux;

    end

    % ===============================
    % UPDATE VOLUME
    % ===============================
    Vv = Vv + dV * dt;

    % ===============================
    % PHYSICAL CLAMPS
    % ===============================

    % No negative volume
    Vv = max(Vv, 0);

    % Cannot exceed pore volume
    poreVol = network.static.merged.poreVolume;
    Vv = min(Vv, poreVol);

    % ===============================
    % STORE
    % ===============================
    network.dynamic.poreVaporVolume = Vv;

end