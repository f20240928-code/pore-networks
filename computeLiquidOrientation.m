function network = computeLiquidOrientation(network)

Throats   = network.static.merged.Throats;
throatVol = network.static.merged.throatVolume;
liquidVol = network.dynamic.liquidvolume(:, end);
Nt        = size(Throats, 1);

if ~isfield(network.dynamic, 'Pl') || isempty(network.dynamic.Pl)
    Pl = zeros(network.static.merged.Np, 1);
else
    Pl = network.dynamic.Pl(:, end);
end

% --- Compute orientation ---
liquidOrientation = zeros(Nt, 2);

for t = 1:Nt
    Vt = throatVol(t);
    if Vt == 0, continue; end

    St = liquidVol(t) / Vt;

    if St >= 1
        liquidOrientation(t, :) = [1 1];
    elseif liquidVol(t) <= Vt * 1e-10
        liquidOrientation(t, :) = [0 0];
    else
        pore_i = Throats(t, 1);
        pore_j = Throats(t, 2);
        if Pl(pore_i) >= Pl(pore_j)
            liquidOrientation(t, :) = [1 0];
        else
            liquidOrientation(t, :) = [0 1];
        end
    end
end

% --- Store as 3D history ---
if ~isfield(network.dynamic, 'liquidOrientation') || ...
        isempty(network.dynamic.liquidOrientation)
    network.dynamic.liquidOrientation = reshape(liquidOrientation, Nt, 2, 1);
else
    network.dynamic.liquidOrientation(:, :, end+1) = liquidOrientation;
end

% --- Cascade: pore volumes first (orientation now current), then saturation ---
network = updatePoreVolume(network);
network = updatePoreSaturation(network);

end