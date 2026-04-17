function network = throatVolumeCalculator(network, blockName)

    if strcmp(blockName, 'interface')

        Throats = network.static.interface.Throats;
        Nt = network.static.interface.Nt;
        r  = network.static.interface.throatRadius;

        throatLength = zeros(Nt,1);
        throatArea   = zeros(Nt,1);
        throatVolume = zeros(Nt,1);

        for t = 1:Nt

            p1 = Throats(t,1);  % porous pore ID
            p2 = Throats(t,2);  % boundary pore ID

            coord1 = network.static.porous.poreCoordinates(p1,:);
            coord2 = network.static.boundary.poreCoordinates(p2,:);

            L = norm(coord2 - coord1);

            throatLength(t) = L;
            throatArea(t)   = pi * r(t)^2;
            throatVolume(t) = throatArea(t) * L;

        end

        network.static.interface.throatLength = throatLength;
        network.static.interface.throatArea   = throatArea;
        network.static.interface.throatVolume = throatVolume;

    else

        block = network.static.(blockName);

        Throats = block.Throats;
        coords  = block.poreCoordinates;
        r       = block.throatRadius;
        Nt      = block.Nt;

        throatLength = zeros(Nt,1);
        throatArea   = zeros(Nt,1);
        throatVolume = zeros(Nt,1);

        for t = 1:Nt

            p1 = Throats(t,1);
            p2 = Throats(t,2);

            L = norm(coords(p2,:) - coords(p1,:));

            throatLength(t) = L;
            throatArea(t)   = pi * r(t)^2;
            throatVolume(t) = throatArea(t) * L;

        end

        network.static.(blockName).throatLength = throatLength;
        network.static.(blockName).throatArea   = throatArea;
        network.static.(blockName).throatVolume = throatVolume;

    end

end