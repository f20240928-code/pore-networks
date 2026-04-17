function network = poreIDGenerator(network)
% -------------------------------------------------------------
% poreIDGenerator
%
% Generates structured 3D pore coordinates + pore geometry
%
% Uses:
%   network.static.porous.grid.nx, ny, nz
%   network.static.porous.grid.dx, dy, dz
%
% Stores:
%   network.static.porous.Np
%   network.static.porous.poreCoordinates
%   network.static.porous.poreRadius
%   network.static.porous.poreVolume
% -------------------------------------------------------------

    nx = network.static.porous.grid.nx;
    ny = network.static.porous.grid.ny;
    nz = network.static.porous.grid.nz;

    dx = network.static.porous.grid.dx;
    dy = network.static.porous.grid.dy;
    dz = network.static.porous.grid.dz;

    Np = nx * ny * nz;
    network.static.porous.Np = Np;

    poreCoords = zeros(Np,3);

    % -------------------------------
    % Generate coordinates
    % -------------------------------
    p = 1;
    for k = 1:nz
        for j = 1:ny
            for i = 1:nx
                poreCoords(p,:) = [(i-1)*dx, (j-1)*dy, (k-1)*dz];
                p = p + 1;
            end
        end
    end

    network.static.porous.poreCoordinates = poreCoords;

    % =========================================================
    % ----------- GEOMETRIC --------------------
    % =========================================================

    % ---- Pore radius (purely geometric assumption) ----
    % Keep simple for now (you can replace with distribution later)

    baseRadius = min([dx, dy, dz]) * 0.2;  % 20% of grid spacing

    poreRadius = baseRadius * ones(Np,1);

    % ---- Pore volume (assuming spherical pores) ----
    poreVolume = (4/3) * pi * (poreRadius).^3;

    % ---- Store in network ----
    network.static.porous.poreRadius = poreRadius;
    network.static.porous.poreVolume = poreVolume;

end