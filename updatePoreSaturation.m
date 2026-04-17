function network = updatePoreSaturation(network)

    % =========================================
    % Extract data
    % =========================================
    poreLiquidVol = network.dynamic.poreLiquidVolume(:,end);
    poreVol       = network.static.merged.poreVolume;

    Np = length(poreVol);

    % =========================================
    % Compute saturation (volume-based)
    % =========================================
    poreS = zeros(Np,1);

    for p = 1:Np

        if poreVol(p) > 0
            poreS(p) = poreLiquidVol(p) / poreVol(p);
        else
            poreS(p) = 0;
        end

    end

    % =========================================
    % Clamp for safety
    % =========================================
    poreS = max(min(poreS,1),0);

    % =========================================
    % Store (time history)
    % =========================================
    if isempty(network.dynamic.poresaturations)
        network.dynamic.poresaturations = poreS;
    else
        network.dynamic.poresaturations(:,end+1) = poreS;
    end

    % =========================================
    % Update conductances
    % =========================================
    network = updateConductances(network);

end