function network = updateThroatSaturation(network)

    throatVol = network.static.merged.throatVolume;

    % Latest liquid column
    liquidVol = network.dynamic.liquidvolume(:,end);

    currentS = liquidVol ./ throatVol;

    if ~isfield(network.dynamic,'throatsaturations') || ...
       isempty(network.dynamic.throatsaturations)

        network.dynamic.throatsaturations = currentS;

    else
        network.dynamic.throatsaturations(:,end+1) = currentS;
    end
    
   % ----- Call compute liquid orientation -----
   network = computeLiquidOrientation(network)


end