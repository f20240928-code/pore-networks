function network = initialiseDynamic(nx, ny, nz, RH, u_air)

% =========================================
% 1. GEOMETRY
% =========================================
network = networkGenerator(nx, ny, nz);

Nt   = network.static.merged.Nt;
Np   = network.static.merged.Np;
Nt_p = network.static.merged.Nt_p;
Nt_i = network.static.merged.Nt_i;
Np_p = network.static.porous.Np;

% =========================================
% 2. PHYSICAL CONSTANTS
% =========================================
network = initialisePhysThermo(network);

network.dynamic.physThermo.RH    = RH;
network.dynamic.physThermo.u_air = u_air;

Pv_inf = computeBoundaryVaporPressure(network);

network.dynamic.physThermo.Pv_inf      = Pv_inf;
network.dynamic.physThermo.Pv_boundary = Pv_inf;

% =========================================
% 3. PREALLOCATION (TIME COLUMN = 1)
% =========================================
network.dynamic.liquidvolume      = zeros(Nt,1);
network.dynamic.vaporvolume       = zeros(Nt,1);

network.dynamic.throatsaturations = zeros(Nt,1);
network.dynamic.poresaturations   = zeros(Np,1);

network.dynamic.poreLiquidVolume  = zeros(Np,1);
network.dynamic.poreVaporVolume   = zeros(Np,1);

network.dynamic.Pv                = zeros(Np,1);
network.dynamic.Pl                = zeros(Np,1);

network.dynamic.vaporFlux_throat  = zeros(Nt,1);

network.dynamic.conductances      = zeros(Nt,1); % placeholder

% =========================================
% 4. ORIENTATION
% =========================================
ori0 = zeros(Nt, 2);
ori0(1:Nt_p, :) = 1;
network.dynamic.liquidOrientation = reshape(ori0, Nt, 2, 1);

% =========================================
% 5. PHASE STRUCT INIT (DON'T MODIFY LATER)
% =========================================
network.dynamic.phase.throatLabel  = zeros(Nt, 1);
network.dynamic.phase.throatPhase  = false(Nt, 1);
network.dynamic.phase.isDryLiquid  = false(Nt, 1);
network.dynamic.phase.isPartial    = false(Nt, 1);
network.dynamic.phase.porePhase    = false(Np, 1);
network.dynamic.phase.isInterface  = false(Nt, 1);

network.dynamic.phase.throatLabel(1:Nt_p) = 1;
network.dynamic.phase.throatPhase(1:Nt_p) = true;

% =========================================
% 6. CLUSTER STRUCT INIT
% =========================================
network.dynamic.liquidClusters.numberOfClusters = 0;
network.dynamic.liquidClusters.Clusters         = {};
network.dynamic.liquidClusters.isolatedThroats  = [];
network.dynamic.liquidClusters.clusterID_pore   = zeros(Np, 1);
network.dynamic.liquidClusters.clusterID_throat = zeros(Nt, 1);

network.dynamic.vaporClusters.numberOfClusters  = 0;
network.dynamic.vaporClusters.Clusters          = {};

network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];

% =========================================
% 7. INITIAL VOLUMES
% =========================================
throatVol = network.static.merged.throatVolume;
poreVol   = network.static.merged.poreVolume;

% ---- THROATS ----

% Porous → liquid
network.dynamic.liquidvolume(1:Nt_p,1) = throatVol(1:Nt_p);

% Interface → vapor
idx_i_start = Nt_p + 1;
idx_i_end   = Nt_p + Nt_i;

network.dynamic.vaporvolume(idx_i_start:idx_i_end,1) = ...
    throatVol(idx_i_start:idx_i_end);

% Boundary → vapor
idx_b_start = idx_i_end + 1;

if idx_b_start <= Nt
    network.dynamic.vaporvolume(idx_b_start:Nt,1) = ...
        throatVol(idx_b_start:Nt);
end

% ---- PORES ----

% Porous → liquid
network.dynamic.poreLiquidVolume(1:Np_p,1) = poreVol(1:Np_p);

% Boundary → vapor
if Np_p < Np
    network.dynamic.poreVaporVolume(Np_p+1:Np,1) = poreVol(Np_p+1:Np);
end

% =========================================
% 8. SATURATION (CRITICAL)
% =========================================

% Throat saturation
network.dynamic.throatsaturations(:,1) = ...
    network.dynamic.liquidvolume(:,1) ./ throatVol;

% Pore saturation
network.dynamic.poresaturations(:,1) = ...
    network.dynamic.poreLiquidVolume(:,1) ./ poreVol;

% Clean numerical issues
network.dynamic.throatsaturations(:,1) = ...
    max(min(network.dynamic.throatsaturations(:,1),1),0);

network.dynamic.poresaturations(:,1) = ...
    max(min(network.dynamic.poresaturations(:,1),1),0);

% =========================================
% 9. PRESSURE FIELDS
% =========================================
Psat = network.dynamic.physThermo.P_sat;

% Vapor pressure
network.dynamic.Pv(1:Np_p,1)     = Psat;
network.dynamic.Pv(Np_p+1:Np,1)  = Pv_inf;

% Liquid pressure
network.dynamic.Pl(1:Np_p,1) = network.dynamic.physThermo.Pg;

% =========================================
% 10. DIFFUSIVE CONDUCTANCE (INITIAL)
% =========================================
A = network.static.merged.throatArea;
L = network.static.merged.throatLength;

phys = network.dynamic.physThermo;

network.dynamic.diffusiveConductance = ...
    (A .* phys.diffusivity ./ L) .* ...
    (phys.Pg * phys.Mv / (phys.R * phys.Tavg));

% =========================================
% 11. CAPILLARY PRESSURE (INITIAL)
% =========================================
network.dynamic.Pc = zeros(Np,1);

% =========================================
% 12. TIME LOG
% =========================================
network.dynamic.timeLog.time = 0;

% =========================================
% 13. CRITICAL HISTORY
% =========================================
network.dynamic.criticalHistory = [];

% =========================================
% 14. PHASE DETECTION
% =========================================
network = phaseClusterFinder(network);

end