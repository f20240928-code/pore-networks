function network = throatMatrixGenerator(network)

    nx = network.static.porous.grid.nx;
    ny = network.static.porous.grid.ny;
    nz = network.static.porous.grid.nz;

    % ===== User-controllable geometric parameters =====
    meanRadius = 5e-5;        
    useSeed    = true;        
    seedValue  = 42;

    if useSeed
        rng(seedValue);
    end

    % Total throats
    Nt = (nx-1)*ny*nz + ...
         nx*(ny-1)*nz + ...
         nx*ny*(nz-1);

    Throats = zeros(Nt, 2, 'uint32');

    t = 1;
    p = 1;

    for k = 1:nz
        for j = 1:ny
            for i = 1:nx

                if i < nx
                    Throats(t,:) = [p, p+1];
                    t = t + 1;
                end

                if j < ny
                    Throats(t,:) = [p, p+nx];
                    t = t + 1;
                end

                if k < nz
                    Throats(t,:) = [p, p+nx*ny];
                    t = t + 1;
                end

                p = p + 1;

            end
        end
    end

    % ==========================================================
    % Simple heterogeneous radii generation
    % ==========================================================

    throatRadius = rand(Nt,1) * meanRadius;

    % If any radius becomes zero, replace with meanRadius
    throatRadius(throatRadius == 0) = meanRadius;

    % ==========================================================

    network.static.porous.Nt = Nt;
    network.static.porous.Throats = Throats;
    network.static.porous.throatRadius = throatRadius;

end