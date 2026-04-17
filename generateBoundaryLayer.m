function network = generateBoundaryLayer(network, nb)
% -------------------------------------------------------------
% generateBoundaryLayer
%
% Generates structured 3D boundary block above topmost z face
% of porous network.
%
% Now also includes:
%   - poreRadius
%   - poreVolume (purely geometric)
% -------------------------------------------------------------

    % --- Extract porous geometry ---
    nx = network.static.porous.grid.nx;
    ny = network.static.porous.grid.ny;
    nz = network.static.porous.grid.nz;

    dx = network.static.porous.grid.dx;
    dy = network.static.porous.grid.dy;
    dz = network.static.porous.grid.dz;

    % --- Total boundary pores ---
    Np_b = nx * ny * nb;
    boundaryCoords = zeros(Np_b, 3);

    % --- Top porous z coordinate ---
    z_top = (nz - 1) * dz;

    % --- Generate boundary coordinates ---
    p = 1;
    for k = 1:nb
        for j = 1:ny
            for i = 1:nx
                x = (i - 1) * dx;
                y = (j - 1) * dy;
                z = z_top + k * dz;

                boundaryCoords(p,:) = [x, y, z];
                p = p + 1;
            end
        end
    end

    % --- Boundary PNP ---
    PNP_b = zeros(Np_b, 6, 'uint32');

    p = 1;
    for k = 1:nb
        for j = 1:ny
            for i = 1:nx

                if i > 1
                    PNP_b(p,1) = p - 1;
                end
                if i < nx
                    PNP_b(p,2) = p + 1;
                end
                if j > 1
                    PNP_b(p,3) = p - nx;
                end
                if j < ny
                    PNP_b(p,4) = p + nx;
                end
                if k > 1
                    PNP_b(p,5) = p - nx*ny;
                end
                if k < nb
                    PNP_b(p,6) = p + nx*ny;
                end

                p = p + 1;
            end
        end
    end

    % --- Boundary throats ---
    Nt_b = (nx-1)*ny*nb + ...
           nx*(ny-1)*nb + ...
           nx*ny*(nb-1);

    Throats_b = zeros(Nt_b, 2, 'uint32');

    t = 1;
    p = 1;

    for k = 1:nb
        for j = 1:ny
            for i = 1:nx

                if i < nx
                    Throats_b(t,:) = [p, p+1];
                    t = t + 1;
                end
                if j < ny
                    Throats_b(t,:) = [p, p+nx];
                    t = t + 1;
                end
                if k < nb
                    Throats_b(t,:) = [p, p+nx*ny];
                    t = t + 1;
                end

                p = p + 1;
            end
        end
    end

    % --- Interface mapping only ---
    interfaceMap = zeros(nx*ny, 2, 'uint32');

    idx = 1;
    for j = 1:ny
        for i = 1:nx
            porousID = i + (j-1)*nx + (nz-1)*nx*ny;
            boundaryID = i + (j-1)*nx;
            interfaceMap(idx,:) = [porousID, boundaryID];
            idx = idx + 1;
        end
    end

    % =========================================================
    % ----------- GEOMETRIC --------------------
    % =========================================================

    % Keep consistent with porous geometry
    baseRadius = min([dx, dy, dz]) * 0.2;

    poreRadius_b = baseRadius * ones(Np_b,1);
    poreVolume_b = (4/3) * pi * (poreRadius_b).^3;

    % =========================================================

    % --- Store boundary block ---
    network.static.boundary.grid.nx = nx;
    network.static.boundary.grid.ny = ny;
    network.static.boundary.grid.nb = nb;
    network.static.boundary.grid.dx = dx;
    network.static.boundary.grid.dy = dy;
    network.static.boundary.grid.dz = dz;

    network.static.boundary.Np = Np_b;
    network.static.boundary.Nt = Nt_b;

    network.static.boundary.poreCoordinates = boundaryCoords;
    network.static.boundary.PNP = PNP_b;
    network.static.boundary.Throats = Throats_b;
    network.static.boundary.interfaceMap = interfaceMap;
    
    network.static.boundary.poreRadius = poreRadius_b;
    network.static.boundary.poreVolume = poreVolume_b;

end