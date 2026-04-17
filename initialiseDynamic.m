function network = initialiseDynamic(nx, ny, nz, RH, u_air)
% initialiseDynamic  Build the full network struct ready for time-stepping.
%
% All dynamic arrays are pre-allocated as column vectors (one time column).
% The porous block starts FULLY saturated.  An ignition cut is made in the
% top-layer of porous throats (those whose centre is closest to the
% interface boundary) by setting their liquid volume to zero.  This creates
% the first receding liquid-vapour meniscus so that phaseClusterFinder can
% immediately detect an interface and solveVaporPressure has a meaningful
% boundary condition from step 1.
%
% NOTE: computeBoundaryVaporPressure is defined once as a local function at
% the bottom of this file.

% =========================================================================
% 1.  GEOMETRY
% =========================================================================
network = networkGenerator(nx, ny, nz);

Nt   = network.static.merged.Nt;
Np   = network.static.merged.Np;
Nt_p = network.static.merged.Nt_p;   % number of porous throats
Nt_i = network.static.merged.Nt_i;   % number of interface throats
Np_p = network.static.porous.Np;     % number of porous pores

% =========================================================================
% 2.  PHYSICAL / THERMODYNAMIC CONSTANTS
% =========================================================================
network = initialisePhysThermo(network);

network.dynamic.physThermo.RH    = RH;
network.dynamic.physThermo.u_air = u_air;

Pv_inf = computeBoundaryVaporPressure(network);

network.dynamic.physThermo.Pv_inf      = Pv_inf;
network.dynamic.physThermo.Pv_boundary = Pv_inf;

% =========================================================================
% 3.  PRE-ALLOCATION  (single time column)
% =========================================================================
throatVol = network.static.merged.throatVolume;
poreVol   = network.static.merged.poreVolume;

network.dynamic.liquidvolume      = zeros(Nt, 1);
network.dynamic.vaporvolume       = zeros(Nt, 1);
network.dynamic.throatsaturations = zeros(Nt, 1);
network.dynamic.poresaturations   = zeros(Np, 1);
network.dynamic.poreLiquidVolume  = zeros(Np, 1);
network.dynamic.poreVaporVolume   = zeros(Np, 1);
network.dynamic.Pv                = zeros(Np, 1);
network.dynamic.Pl                = zeros(Np, 1);
network.dynamic.Pc                = zeros(Np, 1);
network.dynamic.vaporFlux_throat  = zeros(Nt, 1);
network.dynamic.diffusiveConductance = zeros(Nt, 1);

% =========================================================================
% 4.  INITIAL LIQUID / VAPOR VOLUMES
%
%   Porous throats  (1 … Nt_p)       → fully liquid
%   Interface throats (Nt_p+1 … Nt_p+Nt_i) → fully vapor
%   Boundary throats  (Nt_p+Nt_i+1 … Nt)   → fully vapor
%   Porous pores  (1 … Np_p)         → fully liquid
%   Boundary pores (Np_p+1 … Np)     → fully vapor
% =========================================================================

% ---- Throats ----
network.dynamic.liquidvolume(1:Nt_p, 1) = throatVol(1:Nt_p);

idx_i_start = Nt_p + 1;
idx_i_end   = Nt_p + Nt_i;
if idx_i_end >= idx_i_start
    network.dynamic.vaporvolume(idx_i_start:idx_i_end, 1) = ...
        throatVol(idx_i_start:idx_i_end);
end

if idx_i_end + 1 <= Nt
    network.dynamic.vaporvolume(idx_i_end+1:Nt, 1) = ...
        throatVol(idx_i_end+1:Nt);
end

% ---- Pores ----
network.dynamic.poreLiquidVolume(1:Np_p, 1) = poreVol(1:Np_p);
if Np_p < Np
    network.dynamic.poreVaporVolume(Np_p+1:Np, 1) = poreVol(Np_p+1:Np);
end

% =========================================================================
% 5.  IGNITION CUT
%
% To start evaporation immediately we need at least one "dry" porous throat
% (isDryLiquid = true) so that phaseClusterFinder connects the vapor cluster
% to the liquid cluster at the very first step.
%
% Strategy: find the porous throats whose centre z-coordinate is closest
% to the interface plane (maximum z among porous throat centres), pick the
% topmost layer, and set ALL of them to empty (liquidvolume = 0).
% =========================================================================
Throats = network.static.merged.Throats;
coords  = network.static.merged.poreCoordinates;

Nt_p = network.static.merged.Nt_p;
r    = network.static.merged.throatRadius;

% =========================================
% Find top layer pores
% =========================================
z = coords(:,3);
Np_p = network.static.porous.Np;

z_porous = z(1:Np_p);
z_top    = max(z_porous);
z_tol    = (max(z_porous)-min(z_porous))*0.05;

topPores = find(z_porous >= z_top - z_tol);

% =========================================
% Find top-layer throats
% =========================================
topThroats = [];

for t = 1:Nt_p
    i = Throats(t,1);
    j = Throats(t,2);

    if ismember(i, topPores) || ismember(j, topPores)
        topThroats(end+1) = t;
    end
end

% =========================================
% Pick largest radius throat
% =========================================
[~, idx] = max(r(topThroats));
t0 = topThroats(idx);

% =========================================
% Create partial saturation (IGNITION)
% =========================================
network.dynamic.liquidvolume(t0,1) = 0.5 * throatVol(t0);
network.dynamic.vaporvolume(t0,1)  = 0.5 * throatVol(t0);
% =========================================================================
% 6.  SATURATION (derived from volumes — must come after ignition cut)
% =========================================================================
network.dynamic.throatsaturations(:, 1) = ...
    network.dynamic.liquidvolume(:, 1) ./ throatVol;

% Clean floating-point noise
network.dynamic.throatsaturations(:, 1) = ...
    max(min(network.dynamic.throatsaturations(:, 1), 1), 0);

% Pore saturation
network.dynamic.poresaturations(:, 1) = ...
    network.dynamic.poreLiquidVolume(:, 1) ./ poreVol;

network.dynamic.poresaturations(:, 1) = ...
    max(min(network.dynamic.poresaturations(:, 1), 1), 0);

% =========================================================================
% 7.  LIQUID ORIENTATION  (Nt × 2 × 1  — 3-D from the start)
%
% Fully liquid porous throat → both ends liquid [1 1].
% Empty / vapor throat       → both ends vapor  [0 0].
% All non-porous throats are vapor from the beginning.
% =========================================================================
ori0 = zeros(Nt, 2);
for t = 1:Nt_p
    if network.dynamic.throatsaturations(t, 1) >= 1 - 1e-10
        ori0(t, :) = [1 1];
    else
        ori0(t, :) = [0 0];
    end
end
% Non-porous throats: [0 0] (already zero from zeros())

network.dynamic.liquidOrientation = reshape(ori0, Nt, 2, 1);

% =========================================================================
% 8.  PHASE FLAGS  (all Nt × 1 / Np × 1 logical / numeric)
%
% These are PLACEHOLDERS that phaseClusterFinder will overwrite on the
% first call.  We fill them consistently with the initial volume state so
% that any function called before the first phaseClusterFinder call does not
% crash on an empty struct field.
% =========================================================================
isLiquid_init    = network.dynamic.throatsaturations(:, 1) >= 1 - 1e-10;
isDry_init       = network.dynamic.throatsaturations(:, 1) <= 1e-10;
isInterface_init = false(Nt, 1);
isInterface_init(idx_i_start:idx_i_end) = true;

network.dynamic.phase.throatLabel  = zeros(Nt, 1);
network.dynamic.phase.throatPhase  = isLiquid_init;          % fully liquid
network.dynamic.phase.isDryLiquid  = isDry_init & ...
                                      (1:Nt)' <= Nt_p;       % dry porous only
network.dynamic.phase.isPartial    = false(Nt, 1);
network.dynamic.phase.porePhase    = false(Np, 1);
network.dynamic.phase.isInterface  = isInterface_init;
network.dynamic.phase.throatRole   = zeros(Nt, 1);

network.dynamic.phase.porePhase(1:Np_p) = true;

% Set labels for initial fully-liquid throats
network.dynamic.phase.throatLabel(isLiquid_init) = 1;

% =========================================================================
% 9.  CLUSTER STRUCTS
% =========================================================================
network.dynamic.liquidClusters.numberOfClusters = 0;
network.dynamic.liquidClusters.Clusters         = {};
network.dynamic.liquidClusters.isolatedThroats  = [];
network.dynamic.liquidClusters.clusterID_pore   = zeros(Np, 1);
network.dynamic.liquidClusters.clusterID_throat = zeros(Nt, 1);

network.dynamic.vaporClusters.numberOfClusters  = 0;
network.dynamic.vaporClusters.Clusters          = {};

% =========================================================================
% 10.  VAPORISATION QUEUE
% =========================================================================
network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];

% =========================================================================
% 11.  PRESSURE FIELDS
%
% Porous pores:   Pv = Psat  (saturated),  Pl = Pg (gauge ~ ambient)
% Boundary pores: Pv = Pv_inf,             Pl = 0  (not used)
% =========================================================================
Psat = network.dynamic.physThermo.P_sat;
Pg   = network.dynamic.physThermo.Pg;

network.dynamic.Pv(1:Np_p,  1) = Psat;
network.dynamic.Pv(Np_p+1:Np, 1) = Pv_inf;

network.dynamic.Pl(1:Np_p,  1) = Pg;
network.dynamic.Pl(Np_p+1:Np, 1) = 0;

% =========================================================================
% 12.  KELVIN-CORRECTED EQUILIBRIUM Pv*
%
% Pre-allocate so computePvStar can overwrite on first step.
% =========================================================================
network.dynamic.physThermo.Pv_star = Psat * ones(Nt, 1);

% =========================================================================
% 13.  DIFFUSIVE CONDUCTANCE (initial estimate)
% =========================================================================
A    = network.static.merged.throatArea;
L    = network.static.merged.throatLength;
phys = network.dynamic.physThermo;

network.dynamic.diffusiveConductance = ...
    (A .* phys.diffusivity ./ L) .* ...
    (phys.Pg * phys.Mv / (phys.R * phys.Tavg));

% =========================================================================
% 14.  HISTORIES / LOGS
% =========================================================================
network.dynamic.timeLog.time   = 0;
network.dynamic.criticalHistory = [];
network.dynamic.invasionLog     = [];

network.dynamic.history.time        = 0;
network.dynamic.history.S_mean      = 1;
network.dynamic.history.numLiqClust = 0;
network.dynamic.history.numVapClust = 0;
network.dynamic.history.Mdot_total  = 0;
network.dynamic.history.dt          = 0;
network.dynamic.history.numMM       = 0;

% =========================================================================
% 15.  PHASE + CLUSTER DETECTION (first call)
%
% Must be LAST — it needs all fields above to exist.
% After this call liquidClusters, vaporClusters and phase flags are
% fully consistent with the initial saturation field.
% =========================================================================
network = phaseClusterFinder(network);

end

% =========================================================================
% LOCAL HELPER
% =========================================================================
function Pv_inf = computeBoundaryVaporPressure(network)
% Simple RH-based boundary vapour pressure with physical safety clamp.
% The advective (u_air) correction is intentionally omitted here: it
% belongs in the external mass-transfer coefficient, not in the bulk
% driving potential.

    phys   = network.dynamic.physThermo;
    RH     = phys.RH;
    Psat   = phys.P_sat;
    Pg     = phys.Pg;

    Pv_inf = RH * Psat;

    % Safety bounds
    Pv_inf = min(Pv_inf, 0.95 * Pg);
    Pv_inf = max(Pv_inf, 0);

end