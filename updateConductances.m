function network = updateConductances(network)

    throatVol = network.static.merged.throatVolume;
    throatLen = network.static.merged.throatLength;
    throatRad = network.static.merged.throatRadius;

    vaporVol = network.dynamic.vaporvolume(:,end);

    phys = network.dynamic.physThermo;

    D_v = phys.diffusivity;
    Pg  = phys.Pg;
    Mv  = phys.Mv;
    R   = phys.R;
    T   = phys.Tavg;

    Nt = length(throatVol);

    G_diff = zeros(Nt,1);

    for t = 1:Nt

        Sv = vaporVol(t) / throatVol(t);

        if Sv > 0
            A = pi * throatRad(t)^2;   % IMPORTANT: no Sv scaling
            L = throatLen(t);

            G_diff(t) = (A * D_v / L) * (Pg * Mv / (R * T));
        else
            G_diff(t) = 0;
        end
    end

    % Store diffusive conductance
    if ~isfield(network.dynamic,'diffusiveConductance') || ...
       isempty(network.dynamic.diffusiveConductance)

        network.dynamic.diffusiveConductance = G_diff;
    else
        network.dynamic.diffusiveConductance(:,end+1) = G_diff;
    end

    % Cascade
    network = solveVaporPressure(network);

end