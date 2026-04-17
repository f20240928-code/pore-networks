function network = throatsConnectedToPoreGenerator(network, blockName)
% -------------------------------------------------------------
% throatsConnectedToPoreGenerator
%
% Generates TNP matrix for structured Cartesian blocks:
%   'porous'
%   'boundary'
%
% NOT for merged.
% -------------------------------------------------------------

    block = network.static.(blockName);

    Throats = block.Throats;
    Np      = block.Np;
    Nt      = block.Nt;

    nx = block.grid.nx;
    ny = block.grid.ny;

    TNP = zeros(Np, 6, 'uint32');

    for t = 1:Nt

        p1 = Throats(t,1);
        p2 = Throats(t,2);

        diff = int32(p2) - int32(p1);

        if diff == 1
            TNP(p1,2) = t;
            TNP(p2,1) = t;

        elseif diff == nx
            TNP(p1,4) = t;
            TNP(p2,3) = t;

        elseif diff == nx*ny
            TNP(p1,6) = t;
            TNP(p2,5) = t;

        else
            error('Invalid structured throat connectivity in block "%s".', blockName);
        end

    end

    network.static.(blockName).TNP = TNP;

end