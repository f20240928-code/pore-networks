function network = pnpMatrixGenerator(network)
% -------------------------------------------------------------
% pnpMatrixGenerator
%
% Generates PNP matrix for porous block.
%
% Uses:
%   network.static.porous.grid.*
%   network.static.porous.Np
%
% Stores:
%   network.static.porous.PNP
% -------------------------------------------------------------

    nx = network.static.porous.grid.nx;
    ny = network.static.porous.grid.ny;
    nz = network.static.porous.grid.nz;

    Np = network.static.porous.Np;

    PNP = zeros(Np, 6, 'uint32');

    p = 1;

    for k = 1:nz
        for j = 1:ny
            for i = 1:nx

                if i > 1
                    PNP(p,1) = p - 1;
                end
                if i < nx
                    PNP(p,2) = p + 1;
                end
                if j > 1
                    PNP(p,3) = p - nx;
                end
                if j < ny
                    PNP(p,4) = p + nx;
                end
                if k > 1
                    PNP(p,5) = p - nx*ny;
                end
                if k < nz
                    PNP(p,6) = p + nx*ny;
                end

                p = p + 1;

            end
        end
    end

    network.static.porous.PNP = PNP;

end