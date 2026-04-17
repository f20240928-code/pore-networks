function network = networkGenerator(nx, ny, nz)
% -------------------------------------------------------------
% networkGenerator
%
% Master geometry builder.
% Pure geometry.
% -------------------------------------------------------------

    % ----------------------------------------------------------
    % Get geometry parameters
    % ----------------------------------------------------------
    phys = physGeom();

    % ----------------------------------------------------------
    % Initialize struct
    % ----------------------------------------------------------
    network = struct();
    network.static = struct();

    % ----------------------------------------------------------
    % POROUS GRID PARAMETERS
    % ----------------------------------------------------------
    network.static.porous.grid.nx = nx;
    network.static.porous.grid.ny = ny;
    network.static.porous.grid.nz = nz;

    network.static.porous.grid.dx = phys.dx;
    network.static.porous.grid.dy = phys.dy;
    network.static.porous.grid.dz = phys.dz;

    % ==========================================================
    % 1) POROUS GEOMETRY
    % ==========================================================
    network = poreIDGenerator(network);
    network = pnpMatrixGenerator(network);
    network = throatMatrixGenerator(network);
    network = throatsConnectedToPoreGenerator(network,'porous');

    % ---- Assign uniform throat radius
    Nt_p = network.static.porous.Nt;
 

    % ---- Compute porous throat volumes
    network = throatVolumeCalculator(network, 'porous');


    % ==========================================================
    % 2) BOUNDARY GEOMETRY
    % ==========================================================
    network = generateBoundaryLayer(network, phys.nb);

    Nt_b = network.static.boundary.Nt;
    network.static.boundary.throatRadius = phys.r_t * ones(Nt_b,1);

    network = throatVolumeCalculator(network, 'boundary');
    network = throatsConnectedToPoreGenerator(network,'boundary');

    % ==========================================================
    % 3) INTERFACE THROATS
    % ==========================================================
    network = interfaceThroatGenerator(network);

    Nt_i = network.static.interface.Nt;
    network.static.interface.throatRadius = phys.r_t * ones(Nt_i,1);

    network = throatVolumeCalculator(network, 'interface');


    % ==========================================================
    % 4) MERGE GEOMETRY
    % ==========================================================
    network = mergeGeometry(network);

end