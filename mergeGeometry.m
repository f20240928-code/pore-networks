function network = mergeGeometry(network)

    porous    = network.static.porous;
    boundary  = network.static.boundary;
    interface = network.static.interface;

    % ===============================================================
    % COUNTS
    % ===============================================================
    Np_p = porous.Np;
    Nt_p = porous.Nt;

    Np_b = boundary.Np;
    Nt_b = boundary.Nt;

    Nt_i = interface.Nt;

    Np_total = Np_p + Np_b;
    Nt_total = Nt_p + Nt_i + Nt_b;

    % ===============================================================
    % PORE GEOMETRY
    % ===============================================================
    mergedCoords      = [porous.poreCoordinates; boundary.poreCoordinates];
    merged_poreRadius = [porous.poreRadius;      boundary.poreRadius];
    merged_poreVolume = [porous.poreVolume;      boundary.poreVolume];

    % ===============================================================
    % GET GRID SIZE FROM Np (SAFE FOR CUBIC GRID)
    % ===============================================================
    Nx = round(nthroot(Np_p,3));
    Ny = Nx;
    Nz = Nx;

    pores = reshape(1:Np_p, [Nx, Ny, Nz]);

    % ===============================================================
    % REORDER POROUS THROATS (LAYER-WISE X → Y)
    % ===============================================================
    porousOrdered = [];

    for z = 1:Nz

        % X-direction
        for y = 1:Ny
            for x = 1:Nx-1
                i = pores(x,y,z);
                j = pores(x+1,y,z);
                porousOrdered(end+1,:) = [i j];
            end
        end

        % Y-direction
        for x = 1:Nx
            for y = 1:Ny-1
                i = pores(x,y,z);
                j = pores(x,y+1,z);
                porousOrdered(end+1,:) = [i j];
            end
        end
    end

    % Z-direction (interlayer)
    zThroats = [];
    for z = 1:Nz-1
        for y = 1:Ny
            for x = 1:Nx
                i = pores(x,y,z);
                j = pores(x,y,z+1);
                zThroats(end+1,:) = [i j];
            end
        end
    end

    Throats_p = [porousOrdered; zThroats];

    % ===============================================================
    % INTERFACE (UNCHANGED)
    % ===============================================================
    Throats_i = interface.Throats;
    Throats_i(:,2) = Throats_i(:,2) + Np_p;

    % ===============================================================
    % BOUNDARY (UNCHANGED — NO RESHAPE)
    % ===============================================================
    Throats_b = boundary.Throats + Np_p;

    % ===============================================================
    % FINAL MERGE
    % ===============================================================
    mergedThroats = [Throats_p; Throats_i; Throats_b];

    % ===============================================================
    % THROAT GEOMETRY
    % ===============================================================
    merged_throatLength = [porous.throatLength; interface.throatLength; boundary.throatLength];
    merged_throatArea   = [porous.throatArea;   interface.throatArea;   boundary.throatArea];
    merged_throatVolume = [porous.throatVolume; interface.throatVolume; boundary.throatVolume];
    merged_throatRadius = [porous.throatRadius; interface.throatRadius; boundary.throatRadius];

    % ===============================================================
    % BUILD TNP
    % ===============================================================
    TNP = zeros(Np_total, 6, 'uint32');

    for t = 1:Nt_total
        p1 = mergedThroats(t,1);
        p2 = mergedThroats(t,2);

        TNP(p1,:) = updateTNP(TNP(p1,:), t);
        TNP(p2,:) = updateTNP(TNP(p2,:), t);
    end

    % ===============================================================
    % BUILD PNP
    % ===============================================================
    PNP = zeros(Np_total, 6, 'uint32');

    for t = 1:Nt_total
        p1 = mergedThroats(t,1);
        p2 = mergedThroats(t,2);

        PNP(p1,:) = updatePNP(PNP(p1,:), p2);
        PNP(p2,:) = updatePNP(PNP(p2,:), p1);
    end

    % ===============================================================
    % STORE
    % ===============================================================
    network.static.merged.Np = Np_total;
    network.static.merged.Nt = Nt_total;

    network.static.merged.Nt_p = Nt_p;
    network.static.merged.Nt_i = Nt_i;
    network.static.merged.Nt_b = Nt_b;

    network.static.merged.Np_p = Np_p;

    network.static.merged.interfaceStart = Nt_p + 1;
    network.static.merged.interfaceEnd   = Nt_p + Nt_i;

    network.static.merged.boundaryStart  = Nt_p + Nt_i + 1;
    network.static.merged.boundaryEnd    = Nt_total;

    network.static.merged.vaporPoreStart = Np_p + 1;

    network.static.merged.poreCoordinates = mergedCoords;
    network.static.merged.Throats         = mergedThroats;
    network.static.merged.TNP             = TNP;
    network.static.merged.PNP             = PNP;

    network.static.merged.throatLength = merged_throatLength;
    network.static.merged.throatArea   = merged_throatArea;
    network.static.merged.throatVolume = merged_throatVolume;
    network.static.merged.throatRadius = merged_throatRadius;

    network.static.merged.poreRadius = merged_poreRadius;
    network.static.merged.poreVolume = merged_poreVolume;

end

% ===============================================================
% HELPERS
% ===============================================================
function row = updateTNP(row, throatID)
    idx = find(row == 0, 1);
    if ~isempty(idx)
        row(idx) = throatID;
    end
end

function row = updatePNP(row, neighbour)
    idx = find(row == 0, 1);
    if ~isempty(idx)
        row(idx) = neighbour;
    end
end