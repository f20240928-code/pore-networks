function network = updatePhaseLabels(network)

throatS = network.dynamic.throatsaturations(:, end);

% ----------------------------------
% Phase classification
% ----------------------------------
isVapor     = (throatS == 0);
isLiquid    = (throatS == 1);
isPartial   = (throatS > 0 & throatS < 1);

% ----------------------------------
% Interface = touching vapor + liquid
% ----------------------------------
Throats = network.static.merged.Throats;

isInterface = false(length(throatS),1);

for t = 1:length(throatS)

    if isPartial(t)
        isInterface(t) = true;
        continue;
    end

    % check neighbors
    i = Throats(t,1);
    j = Throats(t,2);

    if (isVapor(t) && isLiquid(t)) || isPartial(t)
        isInterface(t) = true;
    end
end

% ----------------------------------
% Store
% ----------------------------------
network.dynamic.phase.isInterface = isInterface;
network.dynamic.phase.isPartial   = isPartial;
network.dynamic.phase.isDryLiquid = isLiquid;

network.dynamic.phase.throatLabel = zeros(length(throatS),1);
network.dynamic.phase.throatLabel(isVapor) = -1;
network.dynamic.phase.throatLabel(isLiquid) = 1;

end