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
function Pv_inf = computeBoundaryVaporPressure(network)

    % =====================================
    % Extract Physical Parameters
    % =====================================
    phys = network.dynamic.physThermo;

    RH   = phys.RH;
    Psat = phys.P_sat;
    Pg   = phys.Pg;

    % =====================================
    % 1. Boundary vapor pressure
    % =====================================
    Pv_inf = RH * Psat;

    % =====================================
    % 2. Safety bounds
    % =====================================
    Pv_inf = min(Pv_inf, 0.95 * Pg);
    Pv_inf = max(Pv_inf, 0);

end
function boundaryVaporPressure = computeBoundaryVaporPressure(network)

    % ==============================
    % SAFETY: ensure physThermo exists
    % ==============================
    if ~isfield(network, 'dynamic') || ...
       ~isfield(network.dynamic, 'physThermo')

        error('physThermo not initialized before calling computeBoundaryVaporPressure');
    end

    % ==============================
    % Extract Physical Data
    % ==============================
    phys  = network.dynamic.physThermo;

    RH    = phys.RH;
    u_air = phys.u_air;
    Psat  = phys.P_sat;
    Dv    = phys.diffusivity;
    Pg    = phys.Pg;

    % ==============================
    % Geometry (robust access)
    % ==============================
    throatLen = network.static.merged.throatLength;

    % Handle missing fields safely
    if isfield(network.static.merged, 'Nt_p')
        Nt_p = network.static.merged.Nt_p;
    else
        Nt_p = 0;
    end

    if isfield(network.static.merged, 'Nt_i')
        Nt_i = network.static.merged.Nt_i;
    else
        Nt_i = 0;
    end

    % ==============================
    % 1. RH Contribution
    % ==============================
    Pv_RH = RH * Psat;

    % ==============================
    % 2. Flow Contribution (stable)
    % ==============================
    Pv_flow = 0;

    if Nt_i > 0 && Nt_p > 0

        interstitialIDs = (Nt_p + 1):(Nt_p + Nt_i);

        % Safety check
        interstitialIDs = interstitialIDs(interstitialIDs <= length(throatLen));

        if ~isempty(interstitialIDs)

            L_int = mean(throatLen(interstitialIDs));

            % Peclet number
            Pe = u_air * L_int / Dv;

            % Clamp to avoid blow-up
            Pe = min(max(Pe, 0), 10);

            % Scaled contribution
            Pv_flow = 0.1 * Pe * Psat;

        end
    end

    % ==============================
    % 3. Total Boundary Vapor Pressure
    % ==============================
    boundaryVaporPressure = Pv_RH + Pv_flow;

    % ==============================
    % 4. Safety clamp (critical)
    % ==============================
    boundaryVaporPressure = min(boundaryVaporPressure, 0.95 * Pg);

    % Also ensure non-negative
    boundaryVaporPressure = max(boundaryVaporPressure, 0);

end
function network = phaseClusterFinder(network)

Throats = network.static.merged.Throats;
TNP     = network.static.merged.TNP;
Nt      = network.static.merged.Nt;
Np      = network.static.merged.Np;

LIQUID_THROAT_MAX = network.static.merged.Nt_p;
INTERFACE_START   = network.static.merged.interfaceStart;
INTERFACE_END     = network.static.merged.interfaceEnd;
BOUNDARY_START    = network.static.merged.boundaryStart;
VAPOR_PORE_MIN    = network.static.merged.vaporPoreStart;

ori = network.dynamic.liquidOrientation(:,:,end);

% ==========================================================================
% THROAT CLASSIFICATION
%
% Saturation-based for porous throats (consistent with Eq. 4.20):
%   isLiquid(t)    : porous throat, S >= 1-tol  (fully liquid)
%   isDryLiquid(t) : porous throat, S <= tol    (formerly liquid, now empty)
%                    → these create the receding surface
%   isPartial(t)   : porous throat, 0 < S < 1   (partially filled)
%                    → interface BC: u_j = ln(Pg - Psat)
%
% Structural for non-porous throats:
%   isInterface(t) : interface throat (Nt_p+1 .. Nt_p+Nt_i)
%   isVapor(t)     : boundary throat  (Nt_p+Nt_i+1 .. Nt)
% ==========================================================================

% Safe saturation read
if ~isfield(network.dynamic,'throatsaturations') || ...
        isempty(network.dynamic.throatsaturations)
    liquidVol = network.dynamic.liquidvolume(:,end);
    throatVol = network.static.merged.throatVolume;
    throatS   = liquidVol ./ throatVol;
else
    throatS = network.dynamic.throatsaturations(:,end);
end

tol = 1e-10;

% Initialise all flags
isLiquid    = false(Nt, 1);
isDryLiquid = false(Nt, 1);
isPartial   = false(Nt, 1);
isInterface = false(Nt, 1);
isVapor     = false(Nt, 1);

% Porous throats — classify by saturation
for t = 1:LIQUID_THROAT_MAX
    S = throatS(t);
    if S >= 1 - tol
        isLiquid(t)    = true;
    elseif S <= tol
        isDryLiquid(t) = true;   % empty porous throat — receding surface
    else
        isPartial(t)   = true;   % partially filled — interface BC
    end
end

% Non-porous throats — classify by structural position
for t = INTERFACE_START:INTERFACE_END
    isInterface(t) = true;
end
for t = BOUNDARY_START:Nt
    isVapor(t) = true;
end

% DFS traversal uses isLiquid (fully liquid porous throats only)
% Partially filled throats are not traversed — they are boundary throats
% of the liquid cluster (liquid on one side, vapor/partial on the other)

hasRealVapor = any(isVapor) || any(isInterface);

% ==========================================================================
% INITIALISE CLUSTER DETECTION
% ==========================================================================
throatLabel      = zeros(Nt, 1);
ClusterID_throat = zeros(Nt, 1);
ClusterID_pore   = zeros(Np, 1);

Clusters     = {};
numClusters  = 0;
visitedPores = false(Np, 1);

% ==========================================================================
% LIQUID CLUSTER DETECTION — PORE-BASED DFS
% Traverses only fully liquid porous throats (isLiquid).
% ==========================================================================
for p = 1:Np

    if visitedPores(p),     continue; end
    if p >= VAPOR_PORE_MIN, continue; end

    row         = TNP(p, :);
    neigh       = row(row > 0);
    liquidNeigh = neigh(isLiquid(neigh));

    if isempty(liquidNeigh), continue; end

    isPoreLiquid = false;
    for t = liquidNeigh
        i     = Throats(t, 1);
        j     = Throats(t, 2);
        ori_t = ori(t, :);
        if (i==p && ori_t(1)==1) || (j==p && ori_t(2)==1)
            isPoreLiquid = true;
            break;
        end
    end

    if ~isPoreLiquid, continue; end

    numClusters         = numClusters + 1;
    cid                 = numClusters;
    stack               = p;
    cluster_pores       = [];
    cluster_throats     = [];
    visitedThroatsLocal = false(Nt, 1);

    while ~isempty(stack)

        curr       = stack(end);
        stack(end) = [];

        if visitedPores(curr),     continue; end
        visitedPores(curr) = true;
        if curr >= VAPOR_PORE_MIN, continue; end

        row_c    = TNP(curr, :);
        neigh_c  = row_c(row_c > 0);
        lNeigh_c = neigh_c(isLiquid(neigh_c));

        isLiquidHere = false;
        for t = lNeigh_c
            i     = Throats(t, 1);
            j     = Throats(t, 2);
            ori_t = ori(t, :);
            if (i==curr && ori_t(1)==1) || (j==curr && ori_t(2)==1)
                isLiquidHere = true;
                break;
            end
        end

        if ~isLiquidHere, continue; end

        cluster_pores(end+1) = curr; %#ok<AGROW>

        for t = lNeigh_c
            if visitedThroatsLocal(t), continue; end

            i     = Throats(t, 1);
            j     = Throats(t, 2);
            ori_t = ori(t, :);

            if i==curr && ori_t(1)==1
                other = j;
            elseif j==curr && ori_t(2)==1
                other = i;
            else
                continue
            end

            visitedThroatsLocal(t) = true;
            cluster_throats(end+1) = t; %#ok<AGROW>

            if ~visitedPores(other) && other >= 1 && other < VAPOR_PORE_MIN
                stack(end+1) = other; %#ok<AGROW>
            end
        end
    end

    cluster_pores   = unique(cluster_pores);
    cluster_throats = unique(cluster_throats);

    throatLabel(cluster_throats)      = 1;
    ClusterID_throat(cluster_throats) = cid;
    ClusterID_pore(cluster_pores)     = cid;

    % ------------------------------------------------------------------
    % BOUNDARY THROAT DETECTION
    % A cluster throat (fully liquid) is a boundary throat when either
    % of its pores is exposed to vapor. Exposure means having a neighbour
    % throat that is:
    %   (a) isVapor    — boundary block throat
    %   (b) isInterface — structural interface throat
    %   (c) isDryLiquid — emptied porous throat (receding surface)
    %   (d) isPartial  — partially filled throat (liquid-vapor interface)
    % ------------------------------------------------------------------
    bThroats = [];

    for t2 = cluster_throats
        i2 = Throats(t2, 1);
        j2 = Throats(t2, 2);

        if poreExposedToVapor(i2, TNP, isVapor, isInterface, isDryLiquid, isPartial) || ...
           poreExposedToVapor(j2, TNP, isVapor, isInterface, isDryLiquid, isPartial)
            bThroats(end+1) = t2; %#ok<AGROW>
        end
    end

    Clusters{cid}.ID              = cid;
    Clusters{cid}.Pores           = cluster_pores;
    Clusters{cid}.Throats         = cluster_throats;
    Clusters{cid}.BoundaryThroats = unique(bThroats);
end

% ==========================================================================
% VAPOR CLUSTER — FULL DOMAIN (not just boundary)
% ==========================================================================

visited   = false(Np,1);
clusterID = 0;
vaporClusters = {};

% Define vapor-accessible throats
isVaporPath = isVapor | isInterface | isDryLiquid | isPartial;

for p = 1:Np

    if visited(p), continue; end

    % Check if pore is vapor-accessible
    row   = TNP(p,:);
    neigh = row(row > 0);

    if isempty(neigh), continue; end

    if ~any(isVaporPath(neigh))
        continue; % not part of vapor region
    end

    % Start DFS
    stack = p;
    pores_in_cluster   = [];
    throats_in_cluster = [];

    while ~isempty(stack)

        node = stack(end);
        stack(end) = [];

        if visited(node), continue; end
        visited(node) = true;

        pores_in_cluster(end+1) = node; %#ok<AGROW>

        connT = TNP(node,:);
        connT = connT(connT > 0);

        for k = 1:length(connT)
            t = connT(k);

            if ~isVaporPath(t), continue; end

            throats_in_cluster(end+1) = t; %#ok<AGROW>

            p1 = Throats(t,1);
            p2 = Throats(t,2);
            nbr = p1 + p2 - node;

            if ~visited(nbr)
                stack(end+1) = nbr; %#ok<AGROW>
            end
        end
    end

    if ~isempty(pores_in_cluster)
        clusterID = clusterID + 1;

        vaporClusters{clusterID}.ID      = clusterID;
        vaporClusters{clusterID}.Pores   = unique(pores_in_cluster(:));
        vaporClusters{clusterID}.Throats = unique(throats_in_cluster(:));
    end
end

network.dynamic.vaporClusters.numberOfClusters = clusterID;
network.dynamic.vaporClusters.Clusters         = vaporClusters;
% ==========================================================================
% ISOLATED THROATS
% ==========================================================================
for t = 1:Nt
    if throatLabel(t) ~= 0, continue; end
    if isLiquid(t) || isPartial(t)
        throatLabel(t) = 2;
    else
        throatLabel(t) = -2;
    end
end

isolatedLiquidThroats = find(throatLabel == 2);

% ==========================================================================
% STORE
% ==========================================================================
network.dynamic.liquidClusters.numberOfClusters = numClusters;
network.dynamic.liquidClusters.clusterID_pore   = ClusterID_pore;
network.dynamic.liquidClusters.clusterID_throat = ClusterID_throat;
network.dynamic.liquidClusters.Clusters         = Clusters;
network.dynamic.liquidClusters.isolatedThroats  = isolatedLiquidThroats;

network.dynamic.phase.throatLabel  = throatLabel;
network.dynamic.phase.throatPhase  = isLiquid;
network.dynamic.phase.isDryLiquid  = isDryLiquid;
network.dynamic.phase.isPartial    = isPartial;
network.dynamic.phase.porePhase    = ClusterID_pore > 0;
network.dynamic.phase.isInterface  = isInterface;

end

% ==========================================================================
% LOCAL HELPER — now checks isPartial as well as isDryLiquid
% ==========================================================================
function result = poreExposedToVapor(poreID, TNP, isVapor, isInterface, isDryLiquid, isPartial)
    result = false;
    row    = TNP(poreID, :);
    neigh  = row(row > 0);
    for t = neigh
        if isVapor(t) || isInterface(t) || isDryLiquid(t) || isPartial(t)
            result = true;
            return;
        end
    end
end
function network = solveVaporPressure(network)
% Solves vapor diffusion field using log-transform per Eq. (4.17-4.25).
%
% Gas pores GP: solve for ui = ln(Pg - Pv,i)
% BC at partially-filled throat neighbour (0 < Sj < 1): bj = ln(Pg - Psat)
% BC at open boundary layer pores: bj = ln(Pg - Pv_inf)

Throats       = network.static.merged.Throats;
TNP           = network.static.merged.TNP;
Np            = network.static.merged.Np;
Np_porous     = network.static.porous.Np;
VAPOR_PORE_MIN = network.static.merged.vaporPoreStart;

Aij   = network.static.merged.throatArea;
Lij   = network.static.merged.throatLength;

phys   = network.dynamic.physThermo;
Pg     = phys.Pg;
Mv     = phys.Mv;
R      = phys.R;
Tavg   = phys.Tavg;
Psat   = phys.P_sat;
Pv_inf = phys.RH * Psat;
D_v    = phys.diffusivity;

% Saturation
if isfield(network.dynamic,'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:,end);
else
    throatS = network.dynamic.liquidvolume(:,end) ./ ...
              network.static.merged.throatVolume;
end

tol_S   = 1e-10;
tol_G   = 1e-20;

% Log BC values (Eq. 4.21)
u_interface = log(max(Pg - Psat,    1e-12));  % bj at liquid-gas interface
u_boundary  = log(max(Pg - Pv_inf,  1e-12));  % bj at open surface

% ==========================================================================
% IDENTIFY GAS PORES (GP)
% Per Eq. (4.18): gas pores are those connected to at least one dry or
% partially-filled throat — i.e. not surrounded entirely by liquid.
% In practice: all pores in the vapor cluster from phaseClusterFinder.
% ==========================================================================
vaporClusters = network.dynamic.vaporClusters.Clusters;

if isempty(vaporClusters)
    % No vapor region yet — fill with Psat everywhere and return
    Pv = Psat * ones(Np,1);
    if isempty(network.dynamic.Pv)
        network.dynamic.Pv = Pv;
    else
        network.dynamic.Pv(:,end+1) = Pv;
    end
    network = solveLiquidPressure(network);
    return
end

% Use the largest vapor cluster (should be one connected region)
[~, idx] = max(cellfun(@(c) length(c.Pores), vaporClusters));
cluster  = vaporClusters{idx};

GP  = unique(cluster.Pores(:));
NGP = length(GP);

map        = zeros(Np,1);
map(GP)    = 1:NGP;

% ==========================================================================
% ASSEMBLE  G * U = B  (Eq. 4.22-4.24)
% ==========================================================================
I_idx = [];
J_idx = [];
V_val = [];
B     = zeros(NGP, 1);

% Pore coordinates for boundary face detection
coords = network.static.merged.poreCoordinates;
% Open surface = far face of boundary block (max z-coordinate)
zCoords     = coords(VAPOR_PORE_MIN:Np, 3);
z_openFace  = max(zCoords);
openFaceTol = (max(zCoords) - min(zCoords)) * 1e-6;

for ii = 1:NGP

    i        = GP(ii);
    diag_sum = 0;

    neighT = TNP(i,:);
    neighT = neighT(neighT > 0);

    for t = neighT

        p1 = Throats(t,1);
        p2 = Throats(t,2);
        j  = p1 + p2 - i;

        % Conductance gij (Eq. 4.16)
        gij = (Aij(t) * D_v / Lij(t)) * (Pg * Mv / (R * Tavg));
        if gij <= tol_G, continue; end

        Sj = throatS(t);

        if j < VAPOR_PORE_MIN
            % -------------------------------------------------------
            % Neighbour is a liquid-block pore (i is boundary block).
            % The throat connecting them determines the BC:
            %   Sj >= 1-tol → fully liquid throat, not a gas path
            %   0 < Sj < 1  → partial throat: interface BC bj = ln(Pg-Psat)
            %   Sj <= tol   → dry throat: j side is exposed gas
            %                  but j is a liquid pore — shouldn't happen
            %                  in a consistent state; skip.
            % -------------------------------------------------------
            if Sj > tol_S && Sj < 1 - tol_S
                % Interface BC (Eq. 4.21, middle case)
                diag_sum  = diag_sum + gij;
                B(ii)     = B(ii) + gij * u_interface;
            end
            % Fully liquid: skip (no vapor flow through liquid throat)
            % Dry but liquid-side pore: skip (inconsistent state)

        elseif map(j) > 0
            % -------------------------------------------------------
            % Internal gas-gas connection — unknown uj
            % -------------------------------------------------------
            jj = map(j);
            I_idx(end+1) = ii;
            J_idx(end+1) = jj;
            V_val(end+1) = -gij;
            diag_sum     = diag_sum + gij;

        else
            % -------------------------------------------------------
            % j is a boundary-block pore outside the cluster map
            % (should not happen with correct cluster detection)
            % Treat as open boundary.
            % -------------------------------------------------------
            diag_sum = diag_sum + gij;
            B(ii)    = B(ii) + gij * u_boundary;
        end
    end

    % Diagonal entry
    if diag_sum < tol_G
        % Isolated node — pin to boundary
        diag_sum = 1;
        B(ii)    = u_boundary;
    end

    I_idx(end+1) = ii;
    J_idx(end+1) = ii;
    V_val(end+1) = diag_sum;
end

G_mat = sparse(I_idx, J_idx, V_val, NGP, NGP);

% ==========================================================================
% ENFORCE DIRICHLET ON OPEN-SURFACE PORES
% Open surface = boundary-block pores on the far face (max z)
% ==========================================================================
for ii = 1:NGP
    i = GP(ii);
    if i <= Np_porous, continue; end   % not a boundary-block pore

    if abs(coords(i,3) - z_openFace) <= openFaceTol
        % Pin to ambient: u = ln(Pg - Pv_inf)
        G_mat(ii,:)   = 0;
        G_mat(ii,ii)  = 1;
        B(ii)         = u_boundary;
    end
end

% ==========================================================================
% SOLVE
% ==========================================================================
[U, flag] = pcg(G_mat, B, 1e-10, 2000);
if flag ~= 0
    % Fall back to direct solver for small systems
    U = G_mat \ B;
end

% ==========================================================================
% RECOVER Pv
% ==========================================================================
Pv = zeros(Np,1);

% Liquid block pores: equilibrium at Psat
for p = 1:VAPOR_PORE_MIN-1
    Pv(p) = Psat;
end

% Gas pores: recover from log-transform
for ii = 1:NGP
    i     = GP(ii);
    Pv(i) = Pg - exp(U(ii));
end

% Physical bounds
Pv = max(Pv, 0);
Pv = min(Pv, Psat);

% ==========================================================================
% STORE
% ==========================================================================
if isempty(network.dynamic.Pv)
    network.dynamic.Pv = Pv;
else
    network.dynamic.Pv(:,end+1) = Pv;
end

network = solveLiquidPressure(network);
end
function network = vaporFluxCalculator(network, dt)

    Throats = network.static.merged.Throats;
    Nt      = network.static.merged.Nt;

    Aij = network.static.merged.throatArea;
    Lij = network.static.merged.throatLength;

    phys = network.dynamic.physThermo;

    Pg   = phys.Pg;
    Mv   = phys.Mv;
    R    = phys.R;
    Tavg = phys.Tavg;
    D_v  = phys.diffusivity;

    % Velocity
    u_air = phys.u_air;

    % Latest Pv
    Pv = network.dynamic.Pv(:,end);

    % Convert to u
    u = log(max(Pg - Pv, 1e-12));

    % Base conductance
    gij = (Aij .* D_v ./ Lij) .* (Pg * Mv / (R * Tavg));

    % Phase info
    isInterface = network.dynamic.phase.isInterface;
    isVapor     = (network.dynamic.phase.throatLabel == -2);

    isVaporPath = ...
        isInterface | ...
        network.dynamic.phase.isDryLiquid | ...
        network.dynamic.phase.isPartial | ...
        isVapor;

    % =========================================
    % Velocity effect
    % =========================================
    Pe = u_air .* Lij ./ D_v;
    Pe = min(max(Pe, 0), 10);

    alpha = 0.2;

    velocityFactor = ones(Nt,1);
    velocityFactor(isInterface | isVapor) = ...
        1 + alpha * Pe(isInterface | isVapor);

    gij_eff = gij .* velocityFactor;

    % =========================================
    % Flux computation
    % =========================================
    Mdot = zeros(Nt,1);

    for t = 1:Nt

        if ~isVaporPath(t)
            continue;
        end

        i = Throats(t,1);
        j = Throats(t,2);

        Mdot(t) = -gij_eff(t) * (u(i) - u(j));

    end

    network.dynamic.vaporFlux_throat = Mdot;

    % =========================================
    % 🔥 CASCADE: Update vapor volume
    % =========================================
    network = updateVaporVolume(network, dt);

end
function network = updateVaporVolume(network, dt)

    Throats = network.static.merged.Throats;
    Nt      = network.static.merged.Nt;
    Np      = network.static.merged.Np;

    Mdot = network.dynamic.vaporFlux_throat;

    % Current vapor volume
    Vv = network.dynamic.poreVaporVolume;

    % Initialise change
    dV = zeros(Np,1);

    % ===============================
    % ACCUMULATE FLUXES
    % ===============================
    for t = 1:Nt

        flux = Mdot(t);

        if flux == 0
            continue;
        end

        i = Throats(t,1);
        j = Throats(t,2);

        % flow from i → j if flux > 0
        dV(i) = dV(i) - flux;
        dV(j) = dV(j) + flux;

    end

    % ===============================
    % UPDATE VOLUME
    % ===============================
    Vv = Vv + dV * dt;

    % ===============================
    % PHYSICAL CLAMPS
    % ===============================

    % No negative volume
    Vv = max(Vv, 0);

    % Cannot exceed pore volume
    poreVol = network.static.merged.poreVolume;
    Vv = min(Vv, poreVol);

    % ===============================
    % STORE
    % ===============================
    network.dynamic.poreVaporVolume = Vv;

end
function network = initialisePhysThermo(network)

    phys = struct();

    % Universal
    phys.R    = 8.314;
    phys.Tavg = 298;
    phys.g    = 9.81;
    % Gas
    phys.Pg = 101325;

    % Vapor properties
    phys.Mv    = 0.018;
    phys.P_sat = 3168;
    phys.diffusivity = 2.5e-5;

    % Liquid properties
    phys.sigma = 0.072;
    phys.rho_l = 1000;
    phys.mu_l  = 1e-3;

    % Contact angle
    phys.theta    = 0;
    phys.cosTheta = cos(phys.theta);

    % Kelvin constant
    phys.KelvinConst = ...
        (2 * phys.sigma * phys.Mv) / ...
        (phys.R * phys.Tavg * phys.rho_l);

    % External inputs (placeholders)
    phys.RH    = [];
    phys.u_air = [];

    % Boundary values (to be set later)
    phys.Pv_inf      = [];
    phys.Pv_boundary = [];

    network.dynamic.physThermo = phys;

end
function network = updatePoreSaturation(network)

    % =========================================
    % Extract data
    % =========================================
    poreLiquidVol = network.dynamic.poreLiquidVolume(:,end);
    poreVol       = network.static.merged.poreVolume;

    Np = length(poreVol);

    % =========================================
    % Compute saturation (volume-based)
    % =========================================
    poreS = zeros(Np,1);

    for p = 1:Np

        if poreVol(p) > 0
            poreS(p) = poreLiquidVol(p) / poreVol(p);
        else
            poreS(p) = 0;
        end

    end

    % =========================================
    % Clamp for safety
    % =========================================
    poreS = max(min(poreS,1),0);

    % =========================================
    % Store (time history)
    % =========================================
    if isempty(network.dynamic.poresaturations)
        network.dynamic.poresaturations = poreS;
    else
        network.dynamic.poresaturations(:,end+1) = poreS;
    end

    % =========================================
    % Update conductances
    % =========================================
    network = updateConductances(network);

end
function network = solveLiquidPressure(network)
% Solves viscous liquid pressure field per cluster.
%
% For each liquid cluster:
%   - Assemble Hagen-Poiseuille conductance matrix over liquid throats
%   - Apply Dirichlet BC at interface throats: Pl = Pv - Pc
%   - Solve sparse linear system
%
% Pc(t) = 2*sigma*cos(theta)/r(t)  [positive, since Pl < Pv at meniscus]

Throats   = network.static.merged.Throats;
Np        = network.static.merged.Np;
throatRad = network.static.merged.throatRadius;
throatLen = network.static.merged.throatLength;

phys   = network.dynamic.physThermo;
mu_l   = phys.mu_l;
sigma  = phys.sigma;
theta  = phys.theta;

VAPOR_PORE_MIN = network.static.merged.vaporPoreStart;

% Current state
if isempty(network.dynamic.Pv)
    Pv = zeros(Np,1);
else
    Pv = network.dynamic.Pv(:,end);
end

if isfield(network.dynamic,'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:,end);
else
    throatS = network.dynamic.liquidvolume(:,end) ./ ...
              network.static.merged.throatVolume;
end

liquidVol = network.dynamic.liquidvolume(:,end);
clusters  = network.dynamic.liquidClusters.Clusters;

tol_S = 1e-10;
Pl_new = zeros(Np,1);

% ==========================================================================
% SOLVE PER CLUSTER
% ==========================================================================
for c = 1:length(clusters)

    pores = clusters{c}.Pores(:);
    n     = length(pores);
    if n == 0, continue; end

    A   = sparse(n, n);
    b   = zeros(n, 1);

    map        = zeros(Np,1);
    map(pores) = 1:n;

    % ------------------------------------------------------------------
    % CONDUCTANCE MATRIX — fully liquid throats within this cluster
    % ------------------------------------------------------------------
    for t = 1:network.static.merged.Nt

        % Only fully liquid throats contribute to viscous flow
        if throatS(t) < 1 - tol_S, continue; end
        if liquidVol(t) <= 0,       continue; end

        i = Throats(t,1);
        j = Throats(t,2);

        if map(i) == 0 || map(j) == 0, continue; end

        r  = throatRad(t);
        L  = throatLen(t);
        G  = (pi * r^4) / (8 * mu_l * L);

        ii = map(i);
        jj = map(j);

        A(ii,ii) = A(ii,ii) + G;
        A(jj,jj) = A(jj,jj) + G;
        A(ii,jj) = A(ii,jj) - G;
        A(jj,ii) = A(jj,ii) - G;
    end

    % ------------------------------------------------------------------
    % INTERFACE BC — at partially-filled throats (0 < S < 1)
    % Pl(liquid_pore) = Pv(gas_side) - Pc(t)
    % where Pc = 2*sigma*cos(theta)/r  [positive]
    % ------------------------------------------------------------------
    refSet = false;

    for t = 1:network.static.merged.Nt

        S = throatS(t);
        if S <= tol_S || S >= 1 - tol_S, continue; end
        if liquidVol(t) <= 0,             continue; end

        i = Throats(t,1);
        j = Throats(t,2);

        % Identify which side is liquid (in this cluster) and which is gas
        liquidPore = 0;
        gasPore    = 0;

        if map(i) ~= 0 && (j >= VAPOR_PORE_MIN || map(j) == 0)
            liquidPore = i;
            gasPore    = j;
        elseif map(j) ~= 0 && (i >= VAPOR_PORE_MIN || map(i) == 0)
            liquidPore = j;
            gasPore    = i;
        elseif map(i) ~= 0 && map(j) == 0
            % j is a liquid-block pore but not in this cluster
            % — could be a dry pore adjacent to interface
            liquidPore = i;
            gasPore    = j;
        elseif map(j) ~= 0 && map(i) == 0
            liquidPore = j;
            gasPore    = i;
        end

        if liquidPore == 0, continue; end

        r  = throatRad(t);
        Pc = (2 * sigma * cos(theta)) / r;   % positive [Pa]

        % BC: Pl(liquidPore) = Pv(gasPore) - Pc
        ll        = map(liquidPore);
        A(ll,:)   = 0;
        A(ll,ll)  = 1;
        b(ll)     = Pv(gasPore) - Pc;
        refSet    = true;
    end

    % ------------------------------------------------------------------
    % FALLBACK — trapped cluster (no interface throats)
    % ------------------------------------------------------------------
    if ~refSet
        A(1,:)  = 0;
        A(1,1)  = 1;
        b(1)    = mean(Pv(pores));
    end

    % ------------------------------------------------------------------
    % SOLVE
    % ------------------------------------------------------------------
    Pl_local = A \ b;

    for k = 1:n
        Pl_new(pores(k)) = Pl_local(k);
    end
end

% ==========================================================================
% STORE
% ==========================================================================
if isempty(network.dynamic.Pl)
    network.dynamic.Pl = Pl_new;
else
    network.dynamic.Pl(:,end+1) = Pl_new;
end

% Store Pc for diagnostics
Pc_new = Pv - Pl_new;
if ~isfield(network.dynamic,'Pc') || isempty(network.dynamic.Pc)
    network.dynamic.Pc = Pc_new;
else
    network.dynamic.Pc(:,end+1) = Pc_new;
end

end
function result = evaporationRateCalculator(network, throatIDs, poreIDs)
% evaporationRateCalculator
%
% Computes evaporation mass flux at interface throats using Eq. (4.25):
%   Mdot_ij = gij * (uj - ui)
% where ui, uj are log-pressure values from the solved Pv field.
%
% Only throats with Mdot > 0 (evaporating) are marked active.

phys   = network.dynamic.physThermo;
Pg     = phys.Pg;
Mv     = phys.Mv;
R_gas  = phys.R;
T      = phys.Tavg;
rho_l  = phys.rho_l;
D_v    = phys.diffusivity;

Throats    = network.static.merged.Throats;
TNP        = network.static.merged.TNP;
throatVol  = network.static.merged.throatVolume;
throatArea = network.static.merged.throatArea;
throatLen  = network.static.merged.throatLength;
poreVol    = network.static.merged.poreVolume;

Pv        = network.dynamic.Pv(:,end);
liquidVol = network.dynamic.liquidvolume(:,end);

if isfield(network.dynamic,'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:,end);
else
    throatS = liquidVol ./ throatVol;
end

hasPoreRadius = isfield(network.static.merged,'poreRadius');
if hasPoreRadius
    poreRad = network.static.merged.poreRadius;
end

% ==========================================================================
% THROAT RESULTS
% ==========================================================================
nT = length(throatIDs);
throatResults(max(nT,1)) = struct('id',0,'Mdot',0,'dt',inf,'active',false);

for k = 1:nT
    t = throatIDs(k);

    V = liquidVol(t);
    S = throatS(t);
    A = throatArea(t);
    L = throatLen(t);

    i = Throats(t,1);
    j = Throats(t,2);

    % Conductance gij (Eq. 4.16)
    gij = (A * D_v / L) * (Pg * Mv / (R_gas * T));

    % Log pressure differences (Eq. 4.20)
    % ui for gas pore (Pv known), uj for gas pore neighbour
    % For a boundary throat: one side is liquid (Pv = Psat),
    % other is gas (Pv < Psat). The flux drives evaporation from liquid.
    ui = log(max(Pg - Pv(i), 1e-12));
    uj = log(max(Pg - Pv(j), 1e-12));

    % Mdot = gij*(uj - ui): positive when gas side has lower Pv
    % (i.e. lower vapor pressure = more driving force for evaporation)
    Mdot = gij * (uj - ui);

    throatResults(k).id = t;

    if Mdot > 0 && V > 0 && S > 0
        throatResults(k).active = true;
        throatResults(k).Mdot   = Mdot;
        throatResults(k).dt     = rho_l * S * V / Mdot;
    else
        throatResults(k).active = false;
        throatResults(k).Mdot   = 0;
        throatResults(k).dt     = inf;
    end
end

% ==========================================================================
% PORE RESULTS
% ==========================================================================
nP = length(poreIDs);
poreResults(max(nP,1)) = struct('id',0,'Mdot',0,'dt',inf,'active',false);

for k = 1:nP
    p  = poreIDs(k);
    Vp = network.dynamic.poreLiquidVolume(p,end);

    if hasPoreRadius
        r_p = poreRad(p);
    else
        r_p = (3*poreVol(p)/(4*pi))^(1/3);
    end
    A_p = pi * r_p^2;
    L_p = 2 * r_p;

    row    = TNP(p,:);
    neighT = row(row > 0);

    Mdot_total = 0;
    for t = neighT
        i   = Throats(t,1);
        j   = Throats(t,2);
        nbr = i + j - p;

        gij  = (throatArea(t)*D_v/throatLen(t)) * (Pg*Mv/(R_gas*T));
        ui   = log(max(Pg - Pv(p),   1e-12));
        uj   = log(max(Pg - Pv(nbr), 1e-12));
        dMdt = gij * (uj - ui);
        if dMdt > 0
            Mdot_total = Mdot_total + dMdt;
        end
    end

    poreResults(k).id = p;
    if Mdot_total > 0 && Vp > 0
        poreResults(k).active = true;
        poreResults(k).Mdot   = Mdot_total;
        poreResults(k).dt     = rho_l * Vp / Mdot_total;
    else
        poreResults(k).active = false;
        poreResults(k).Mdot   = 0;
        poreResults(k).dt     = inf;
    end
end

result.throats = throatResults;
result.pores   = poreResults;
end
function network = computePvStar(network)

    % ==============================
    % Extract physics
    % ==============================
    phys = network.dynamic.physThermo;

    P_sat = phys.P_sat;
    K     = phys.KelvinConst;

    % ==============================
    % Geometry
    % ==============================
    throatRad = network.static.merged.throatRadius;
    Nt        = length(throatRad);

    % ==============================
    % Phase info
    % ==============================
    isPartial   = network.dynamic.phase.isPartial;
    isInterface = network.dynamic.phase.isInterface;

    % ==============================
    % Initialise
    % ==============================
    Pv_star = zeros(Nt,1);

    % ==============================
    % Compute ONLY where needed
    % ==============================
    for t = 1:Nt

        if isPartial(t) || isInterface(t)

            r = throatRad(t);

            if r > 0
                Pv_star(t) = P_sat * exp(-K / r);
            else
                Pv_star(t) = P_sat;  % fallback
            end

        else
            % Not used, but keep safe
            Pv_star(t) = P_sat;
        end
    end

    % ==============================
    % Store
    % ==============================
    network.dynamic.physThermo.Pv_star = Pv_star;

end
function network = invasionPercolation(network, evapResult)
% invasionPercolation  Non-viscous invasion percolation per liquid cluster.
%
% Implements invasion rules from Section 3.2.2.3 / Chapter 4.2.
%
% ROLE IN THE CASCADE
%   Called by runDryingSimulation after evaporationRateCalculator.
%   Does NOT write to liquidvolume or throatsaturations directly.
%   All volume changes go through updateVolume, which fires:
%
%     updateVolume
%       └─ updateThroatSaturation
%             └─ computeLiquidOrientation
%                   └─ updatePoreVolume
%                         └─ updatePoreSaturation
%                               └─ updateConductances
%                                     └─ solveVaporPressure
%                                           └─ solveLiquidPressure
%
% ALGORITHM
%   For each evaporating liquid cluster (sum Mdot_ev > 0):
%     Step 2 — classify as evaporating or not
%     Step 3 — MM throat = argmax(Pl_liquid_side)  over interfacial throats
%              (Eq. 4.26 — highest Pl = lowest Pc = widest throat)
%     Step 4 — dt_m,nc = rho_l * S_MM * V_MM / sum(Mdot_ev,K)  (Eq. 4.27)
%     SM     — all other interface throats receive liquid from MM
%
%   For isolated single throats ST:
%     Step 5 — dt_m,ns = rho_l * S_ns * V_ns / Mdot_ev,ns  (Eq. 4.28)
%
%   Global dt_invasion = min over all clusters and STs.
%   Only MM and ST throats are drained (by Mdot_total * dt / rho_l).
%
% INPUTS
%   network    : struct — post phaseClusterFinder + solveVaporPressure
%   evapResult : struct — from evaporationRateCalculator(network, tIDs, pIDs)
%
% OUTPUT
%   network.dynamic.dt_invasion      scalar timestep [s]
%   network.dynamic.phase.throatRole Nt×1 (0=none,1=MM,2=SM,3=ST)
%   network.dynamic.invasionLog      appended event record

% =========================================================================
% UNPACK
% =========================================================================
Throats   = network.static.merged.Throats;
Nt        = network.static.merged.Nt;
throatVol = network.static.merged.throatVolume;

rho_l = network.dynamic.physThermo.rho_l;

% Current state — read only, never written here
liquidVol = network.dynamic.liquidvolume(:, end);

if isfield(network.dynamic, 'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:, end);
else
    throatS = liquidVol ./ throatVol;
end

Pl = network.dynamic.Pl(:, end);   % from solveLiquidPressure

% Phase flags from most-recent phaseClusterFinder call
isPartial     = network.dynamic.phase.isPartial;
isInterface   = network.dynamic.phase.isInterface;
isInterfacial = isPartial | isInterface;

% Cluster data
clusters      = network.dynamic.liquidClusters.Clusters;
numClusters   = network.dynamic.liquidClusters.numberOfClusters;
singleThroats = network.dynamic.liquidClusters.isolatedThroats;

% Mdot lookup from evapResult (evaporationRateCalculator output)
Mdot_throat = zeros(Nt, 1);
for k = 1:length(evapResult.throats)
    rec = evapResult.throats(k);
    if rec.id > 0 && rec.active
        Mdot_throat(rec.id) = rec.Mdot;
    end
end

% =========================================================================
% INITIALISE OUTPUTS
% =========================================================================
throatRole = zeros(Nt, 1);  % 0=none | 1=MM | 2=SM | 3=ST

defaultRec = struct('clusterID',0,'evaporating',false, ...
                    'MM_throat',0,'SM_throats',[], ...
                    'Mdot_total',0,'dt_m',inf);
if numClusters > 0
    clusterInvasion = repmat(defaultRec, numClusters, 1);
else
    clusterInvasion = defaultRec;
end

% =========================================================================
% STEPS 2–4 — PER CLUSTER
% =========================================================================
for nc = 1:numClusters

    cid      = clusters{nc}.ID;
    bThroats = clusters{nc}.BoundaryThroats;

    % Only throats with an active meniscus
    ifThroats = bThroats(isInterfacial(bThroats));

    clusterInvasion(nc).clusterID = cid;

    if isempty(ifThroats)
        clusterInvasion(nc).evaporating = false;
        continue
    end

    % --- Step 2: classify cluster ----------------------------------------
    Mdot_cluster = sum(Mdot_throat(ifThroats));
    clusterInvasion(nc).Mdot_total = Mdot_cluster;

    if Mdot_cluster <= 0
        clusterInvasion(nc).evaporating = false;
        continue
    end
    clusterInvasion(nc).evaporating = true;

    % --- Step 3: find MM throat (Eq. 4.26) --------------------------------
    % Pl at the liquid-side pore is the correct proxy for Pl,ij.
    % solveLiquidPressure already embeds the Pc jump at each meniscus,
    % so taking max(Pl(i), Pl(j)) selects the liquid-side value.
    Pl_if = zeros(length(ifThroats), 1);
    for k = 1:length(ifThroats)
        t = ifThroats(k);
        Pl_if(k) = max(Pl(Throats(t,1)), Pl(Throats(t,2)));
    end

    [~, idx_MM] = max(Pl_if);
    t_MM = ifThroats(idx_MM);

    clusterInvasion(nc).MM_throat  = t_MM;
    clusterInvasion(nc).SM_throats = ifThroats(ifThroats ~= t_MM);

    throatRole(t_MM)                           = 1;  % MM
    throatRole(clusterInvasion(nc).SM_throats) = 2;  % SM

    % --- Step 4: cluster timestep (Eq. 4.27) ------------------------------
    S_MM = throatS(t_MM);
    V_MM = liquidVol(t_MM);

    if S_MM > 0 && V_MM > 0
        clusterInvasion(nc).dt_m = rho_l * S_MM * V_MM / Mdot_cluster;
    else
        clusterInvasion(nc).dt_m = inf;   % MM already empty
    end
end

% =========================================================================
% STEP 5 — SINGLE THROATS (Eq. 4.28)
% =========================================================================
nST = length(singleThroats);
defaultST = struct('throatID',0,'Mdot',0,'dt_m',inf);
stInvasion = repmat(defaultST, max(nST,1), 1);

for k = 1:nST
    ns      = singleThroats(k);
    Mdot_ns = Mdot_throat(ns);
    stInvasion(k).throatID = ns;
    stInvasion(k).Mdot     = Mdot_ns;

    if Mdot_ns > 0 && throatS(ns) > 0 && liquidVol(ns) > 0
        stInvasion(k).dt_m = rho_l * throatS(ns) * liquidVol(ns) / Mdot_ns;
        throatRole(ns) = 3;  % ST
    else
        stInvasion(k).dt_m = inf;
    end
end

% =========================================================================
% GLOBAL MINIMUM TIMESTEP
% =========================================================================
dt_cluster = inf;
for nc = 1:numClusters
    if isfinite(clusterInvasion(nc).dt_m)
        dt_cluster = min(dt_cluster, clusterInvasion(nc).dt_m);
    end
end

dt_st = inf;
for k = 1:nST
    if isfinite(stInvasion(k).dt_m)
        dt_st = min(dt_st, stInvasion(k).dt_m);
    end
end

dt_global = min(dt_cluster, dt_st);
if ~isfinite(dt_global) || dt_global <= 0
    dt_global = 0;
end

% =========================================================================
% DRAIN VIA updateVolume  (fires full cascade)
%
% Only MM and ST throats lose liquid this step.
% SM throats are explicitly NOT drained — they are fed by capillary
% pumping from the MM throat (Fig. 4.9a).
%
% dV_MM = (Mdot_cluster / rho_l) * dt_global
% dV_ST = (Mdot_ns      / rho_l) * dt_global
%
% Passing all drains in one updateVolume call is critical: it creates
% exactly ONE new time column and fires the cascade exactly once.
% =========================================================================
if dt_global > 0

    drain_ids = zeros(numClusters + nST, 1);
    drain_dV  = zeros(numClusters + nST, 1);
    nDrain    = 0;

    % MM throats
    for nc = 1:numClusters
        if ~clusterInvasion(nc).evaporating, continue; end
        t_MM     = clusterInvasion(nc).MM_throat;
        Mdot_tot = clusterInvasion(nc).Mdot_total;
        if t_MM == 0 || Mdot_tot <= 0, continue; end

        dV = min((Mdot_tot / rho_l) * dt_global, liquidVol(t_MM));
        if dV <= 0, continue; end

        nDrain = nDrain + 1;
        drain_ids(nDrain) = t_MM;
        drain_dV(nDrain)  = dV;
    end

    % ST throats
    for k = 1:nST
        ns      = stInvasion(k).throatID;
        Mdot_ns = stInvasion(k).Mdot;
        if Mdot_ns <= 0, continue; end

        dV = min((Mdot_ns / rho_l) * dt_global, liquidVol(ns));
        if dV <= 0, continue; end

        nDrain = nDrain + 1;
        drain_ids(nDrain) = ns;
        drain_dV(nDrain)  = dV;
    end

    drain_ids = drain_ids(1:nDrain);
    drain_dV  = drain_dV(1:nDrain);

    if nDrain > 0
        % ONE call — ONE new column — cascade fires exactly once
        network = updateVolume(network, drain_ids, drain_dV, [], []);
    end
end

% =========================================================================
% LOG AND EXPOSE
% =========================================================================
invasionLog.dt_global       = dt_global;
invasionLog.clusterInvasion = clusterInvasion;
invasionLog.stInvasion      = stInvasion;
invasionLog.throatRole      = throatRole;

if ~isfield(network.dynamic, 'invasionLog') || ...
        isempty(network.dynamic.invasionLog)
    network.dynamic.invasionLog    = invasionLog;
else
    network.dynamic.invasionLog(end+1) = invasionLog;
end

network.dynamic.dt_invasion      = dt_global;
network.dynamic.phase.throatRole = throatRole;

end
function network = runDryingSimulation(nx, ny, nz, RH, u_air, varargin)
% runDryingSimulation  Pore-network drying simulation timestepper.
%
% USAGE
%   network = runDryingSimulation(nx, ny, nz, RH, u_air)
%   network = runDryingSimulation(nx, ny, nz, RH, u_air, 'Name', Value, ...)
%
% REQUIRED INPUTS
%   nx, ny, nz  : porous block grid dimensions
%   RH          : ambient relative humidity (0–1)
%   u_air       : air velocity at open face (m/s)
%
% OPTIONAL NAME-VALUE PAIRS
%   'tMax'          : end time [s]                        (default: 3600)
%   'dtMin'         : minimum allowed dt [s]              (default: 1e-6)
%   'dtMax'         : maximum allowed dt [s]              (default: 60)
%   'savePath'      : directory for .mat snapshots        (default: '')
%   'saveInterval'  : save every N steps                  (default: 100)
%   'verbose'       : print progress                      (default: true)
%   'plotLive'      : live saturation plot                (default: false)
%   'dryThreshold'  : stop when mean S < this             (default: 0.01)
%
% CASCADE PER TIMESTEP
%
%   ┌─ phaseClusterFinder          (liquid/vapor cluster labels)
%   ├─ computePvStar               (Kelvin-corrected equilibrium Pv)
%   ├─ evaporationRateCalculator   (Mdot at all interfacial throats)
%   │
%   └─ invasionPercolation         (MM/SM/ST classification + dt_invasion)
%         └─ updateVolume          ← SINGLE call, ONE new time column
%               └─ updateThroatSaturation
%                     └─ computeLiquidOrientation
%                           └─ updatePoreVolume
%                                 └─ updatePoreSaturation
%                                       └─ updateConductances
%                                             └─ solveVaporPressure
%                                                   └─ solveLiquidPressure
%
% NOTE: solveVaporPressure and solveLiquidPressure are called inside the
%       cascade triggered by updateVolume → updateConductances.
%       They must NOT be called again in the outer loop.

% =========================================================================
% 0.  PARSE OPTIONS
% =========================================================================
p = inputParser;
addParameter(p, 'tMax',         3600,  @isnumeric);
addParameter(p, 'dtMin',        1e-6,  @isnumeric);
addParameter(p, 'dtMax',        60,    @isnumeric);
addParameter(p, 'savePath',     '',    @ischar);
addParameter(p, 'saveInterval', 100,   @isnumeric);
addParameter(p, 'verbose',      true,  @islogical);
addParameter(p, 'plotLive',     false, @islogical);
addParameter(p, 'dryThreshold', 0.01,  @isnumeric);
parse(p, varargin{:});
opt = p.Results;

% =========================================================================
% 1.  INITIALISE
% =========================================================================
if opt.verbose
    fprintf('\n╔══════════════════════════════════════════╗\n');
    fprintf('║    Pore-Network Drying Simulation         ║\n');
    fprintf('╠══════════════════════════════════════════╣\n');
    fprintf('║  Grid : %3d × %3d × %3d                  ║\n', nx, ny, nz);
    fprintf('║  RH   : %.2f    u_air : %.4f m/s       ║\n', RH, u_air);
    fprintf('╚══════════════════════════════════════════╝\n\n');
end

network = initialiseDynamic(nx, ny, nz, RH, u_air);

Nt_p      = network.static.merged.Nt_p;

% =========================================================================
% 2.  HISTORY INITIALISATION
% =========================================================================
network.dynamic.history.time        = 0;
network.dynamic.history.S_mean      = 1;
network.dynamic.history.numLiqClust = 0;
network.dynamic.history.numVapClust = 0;
network.dynamic.history.Mdot_total  = 0;
network.dynamic.history.dt          = 0;
network.dynamic.history.numMM       = 0;

% =========================================================================
% 3.  LIVE PLOT
% =========================================================================
if opt.plotLive
    hFig  = figure('Name','Drying simulation – live', ...
                   'Color',[0.10 0.10 0.12], 'NumberTitle','off');
    hAx   = axes(hFig, 'Color',[0.10 0.10 0.12], ...
                 'XColor',[0.80 0.80 0.80], 'YColor',[0.80 0.80 0.80], ...
                 'GridColor',[0.35 0.35 0.35]);
    hLine = plot(hAx, NaN, NaN, '-', 'Color',[0.25 0.72 1.0], 'LineWidth', 1.8);
    xlabel(hAx, 'Time (s)',            'Color',[0.80 0.80 0.80]);
    ylabel(hAx, 'Mean throat S (–)',   'Color',[0.80 0.80 0.80]);
    title(hAx,  'Pore-network drying', 'Color','w', 'FontSize', 13);
    ylim(hAx, [0 1.05]);
    grid(hAx, 'on');
    drawnow;
end

% =========================================================================
% 4.  MAIN TIME LOOP
% =========================================================================
t_now = 0;
step  = 0;

while t_now < opt.tMax

    step = step + 1;

    % ------------------------------------------------------------------
    % ① PHASE DETECTION — must be first, all other steps depend on it
    % ------------------------------------------------------------------
    network = phaseClusterFinder(network);

    % ------------------------------------------------------------------
    % ② KELVIN CORRECTION — update Pv_star per throat radius
    % ------------------------------------------------------------------
    network = computePvStar(network);

    % ------------------------------------------------------------------
    % ③ EVAPORATION RATES
    %   Uses Pv and Pl from the PREVIOUS cascade end (or initialisation).
    %   These are up-to-date because the cascade ends with
    %   solveVaporPressure → solveLiquidPressure.
    % ------------------------------------------------------------------
    isPartial_now   = network.dynamic.phase.isPartial;
    isInterface_now = network.dynamic.phase.isInterface;
    interfaceThroats = find(isPartial_now | isInterface_now);

    interfacePores = network.dynamic.poreVaporisationQueue.poreIDs;
    if isempty(interfacePores), interfacePores = []; end

    evapResult = evaporationRateCalculator(network, interfaceThroats, interfacePores);

    % ------------------------------------------------------------------
    % ④ INVASION PERCOLATION
    %   → identifies MM / SM / ST throats
    %   → computes dt_invasion
    %   → calls updateVolume (ONE call)
    % which fires the full cascade internally:
    %       updateThroatSaturation → computeLiquidOrientation
    %       → updatePoreVolume → updatePoreSaturation
    %       → updateConductances → solveVaporPressure → solveLiquidPressure
    % ------------------------------------------------------------------
    network = invasionPercolation(network, evapResult);

    % The timestep is whatever invasionPercolation determined
    dt = network.dynamic.dt_invasion;

    % Guard: if nothing is happening (fully dry or fully liquid) use dtMax
    if dt <= 0 || ~isfinite(dt)
        dt = opt.dtMax;
    end

    % Clamp to user bounds
    dt = max(dt, opt.dtMin);
    dt = min(dt, opt.dtMax);

    % ------------------------------------------------------------------
    % ⑤ ADVANCE TIME
    % ------------------------------------------------------------------
    t_now = t_now + dt;

    % ------------------------------------------------------------------
    % ⑥ DIAGNOSTICS
    % ------------------------------------------------------------------
    throatS_porous = network.dynamic.throatsaturations(1:Nt_p, end);
    S_mean         = mean(throatS_porous);

    nc_liq   = network.dynamic.liquidClusters.numberOfClusters;
    nc_vap   = network.dynamic.vaporClusters.numberOfClusters;
    nMM      = sum(network.dynamic.phase.throatRole == 1);
    Mdot_all = sum([evapResult.throats.Mdot]);

    network.dynamic.history.time(end+1)        = t_now;
    network.dynamic.history.S_mean(end+1)      = S_mean;
    network.dynamic.history.numLiqClust(end+1) = nc_liq;
    network.dynamic.history.numVapClust(end+1) = nc_vap;
    network.dynamic.history.Mdot_total(end+1)  = Mdot_all;
    network.dynamic.history.dt(end+1)          = dt;
    network.dynamic.history.numMM(end+1)       = nMM;

    % ------------------------------------------------------------------
    % ⑦ CONSOLE OUTPUT
    % ------------------------------------------------------------------
    if opt.verbose && (mod(step,10) == 0 || step == 1)
        fprintf('Step %5d | t = %8.3f s | dt = %8.3e s | S = %.4f | LiqClust = %3d | MM = %3d\n', ...
                step, t_now, dt, S_mean, nc_liq, nMM);
    end

    % ------------------------------------------------------------------
    % ⑧ LIVE PLOT UPDATE
    % ------------------------------------------------------------------
    if opt.plotLive && mod(step, 5) == 0
        set(hLine, 'XData', network.dynamic.history.time, ...
                   'YData', network.dynamic.history.S_mean);
        xlim(hAx, [0, max(t_now * 1.1, 1)]);
        drawnow limitrate;
    end

    % ------------------------------------------------------------------
    % ⑨ SNAPSHOT SAVE
    % ------------------------------------------------------------------
    if ~isempty(opt.savePath) && mod(step, opt.saveInterval) == 0
        fname = fullfile(opt.savePath, sprintf('snapshot_%06d.mat', step));
        save(fname, 'network', '-v7.3');
        if opt.verbose
            fprintf('  [snapshot saved → %s]\n', fname);
        end
    end

    % ------------------------------------------------------------------
    % ⑩ TERMINATION CHECKS
    % ------------------------------------------------------------------
    if S_mean < opt.dryThreshold
        if opt.verbose
            fprintf('\n  ✓ Domain dried out  (S = %.5f).  Stopping.\n', S_mean);
        end
        break
    end

    if Mdot_all <= 0 && step > 5
        if opt.verbose
            fprintf('\n  ✓ No active evaporation.  Stopping.\n');
        end
        break
    end

end  % while

% =========================================================================
% 5.  WRAP-UP
% =========================================================================
if opt.verbose
    fprintf('\n──────────────────────────────────────────\n');
    fprintf('  Simulation complete.\n');
    fprintf('  Total steps  : %d\n',   step);
    fprintf('  Simulated t  : %.3f s\n', t_now);
    fprintf('  Final S_mean : %.5f\n', ...
            mean(network.dynamic.throatsaturations(1:Nt_p, end)));
    fprintf('──────────────────────────────────────────\n\n');
end

if opt.plotLive
    set(hLine, 'XData', network.dynamic.history.time, ...
               'YData', network.dynamic.history.S_mean);
    drawnow;
end

end
function network = updateVolume(network, throatIDs, dV_throat, poreIDs, dV_pore)

Nt = size(network.static.merged.throatVolume, 1);
Np = network.static.merged.Np;

if nargin < 4
poreIDs = [];
dV_pore = [];
end

% --- Validation ---
if length(throatIDs) ~= length(dV_throat)
error('updateVolume: throatIDs and dV_throat must have same length.');
end
if length(poreIDs) ~= length(dV_pore)
error('updateVolume: poreIDs and dV_pore must have same length.');
end
if ~isempty(throatIDs) && (any(throatIDs < 1) || any(throatIDs > Nt))
error('updateVolume: invalid throat ID.');
end
if ~isempty(poreIDs) && (any(poreIDs < 1) || any(poreIDs > Np))
error('updateVolume: invalid pore ID.');
end
if any(dV_throat < 0) || any(dV_pore < 0)
error('updateVolume: removal volumes cannot be negative.');
end

% ==========================================================
% 🔥 STEP 1: CREATE NEW TIME COLUMN (CRITICAL FIX)
% ==========================================================
network.dynamic.liquidvolume(:, end+1) = network.dynamic.liquidvolume(:, end);
network.dynamic.vaporvolume(:,  end+1) = network.dynamic.vaporvolume(:,  end);

% Work on NEW column
liquidVol = network.dynamic.liquidvolume(:, end);
vaporVol  = network.dynamic.vaporvolume(:, end);
throatVol = network.static.merged.throatVolume;

% ==========================================================
% 🔥 STEP 2: APPLY UPDATES
% ==========================================================
for k = 1:length(throatIDs)


tid = throatIDs(k);
dV  = dV_throat(k);

% Safety
if abs((liquidVol(tid) + vaporVol(tid)) - throatVol(tid)) > 1e-8
    error('updateVolume: volume inconsistency in throat %d.', tid);
end

% Clamp removal
dV = min(dV, liquidVol(tid));

liquidVol(tid) = liquidVol(tid) - dV;
vaporVol(tid)  = throatVol(tid) - liquidVol(tid);


end

% Write back
network.dynamic.liquidvolume(:, end) = liquidVol;
network.dynamic.vaporvolume(:,  end) = vaporVol;

% ==========================================================
% 🔥 STEP 3: PORE QUEUE (UNCHANGED)
% ==========================================================
if ~isempty(poreIDs)
network.dynamic.poreVaporisationQueue.poreIDs = poreIDs;
network.dynamic.poreVaporisationQueue.dV      = dV_pore;
else
network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];
end

% ==========================================================
% 🔥 STEP 4: CASCADE (NOW CONSISTENT)
% ==========================================================
network = updateThroatSaturation(network);

end
function network = updateThroatSaturation(network)

    throatVol = network.static.merged.throatVolume;

    % Latest liquid column
    liquidVol = network.dynamic.liquidvolume(:,end);

    currentS = liquidVol ./ throatVol;

    if ~isfield(network.dynamic,'throatsaturations') || ...
       isempty(network.dynamic.throatsaturations)

        network.dynamic.throatsaturations = currentS;

    else
        network.dynamic.throatsaturations(:,end+1) = currentS;
    end
    
   % ----- Call compute liquid orientation -----
   network = computeLiquidOrientation(network)


end
function network = updatePoreVolume(network)
% updatePoreVolume
%
% TWO responsibilities:
%
%   1. EXPLICIT VAPORISATION — consumes network.dynamic.poreVaporisationQueue
%      set by updateVolume. Removes the requested liquid volume from the
%      specified pores. Used when timeStepper targets a pore directly.
%
%   2. GEOMETRIC SYNC — for all pores not in the queue, derives liquid/vapor
%      split from connected throat orientations. Since pores are volumeless
%      in the current model, pore liquid volume = poreVol if any connected
%      throat has liquid oriented toward that pore, else 0.
%
% Called by updateVolume, before updateThroatSaturation fires.
% Overwrites current end-column of poreLiquidVolume / poreVaporVolume.

Throats  = network.static.merged.Throats;
TNP      = network.static.merged.TNP;
poreVol  = network.static.merged.poreVolume;
Np       = network.static.merged.Np;

% ==========================================================================
% SAFE ORIENTATION READ
% liquidOrientation does not exist on the very first cascade call fired
% during initialiseDynamic, before computeLiquidOrientation has ever run.
% In that case all pores are liquid (fully saturated), so set them all
% to full and return — no orientation-based sync needed yet.
% ==========================================================================
if ~isfield(network.dynamic, 'liquidOrientation') || ...
        isempty(network.dynamic.liquidOrientation)

    if isempty(network.dynamic.poreLiquidVolume) || ...
            isvector(network.dynamic.poreLiquidVolume)
        network.dynamic.poreLiquidVolume = poreVol;
        network.dynamic.poreVaporVolume  = zeros(Np, 1);
    else
        network.dynamic.poreLiquidVolume(:, end) = poreVol;
        network.dynamic.poreVaporVolume(:,  end) = zeros(Np, 1);
    end

    network.dynamic.poreVaporisationQueue.poreIDs = [];
    network.dynamic.poreVaporisationQueue.dV      = [];
    return
end

% Safe read — handles both 2D (first computeLiquidOrientation call)
% and 3D (all subsequent calls)
ori_raw = network.dynamic.liquidOrientation;
if ndims(ori_raw) == 3
    ori = ori_raw(:, :, end);
else
    ori = ori_raw;
end

% ==========================================================================
% CONSUME VAPORISATION QUEUE
% ==========================================================================
if isfield(network.dynamic, 'poreVaporisationQueue') && ...
        ~isempty(network.dynamic.poreVaporisationQueue.poreIDs)
    qPores = network.dynamic.poreVaporisationQueue.poreIDs;
    qdV    = network.dynamic.poreVaporisationQueue.dV;
else
    qPores = [];
    qdV    = [];
end

% Current pore volumes
if isempty(network.dynamic.poreLiquidVolume)
    poreLiquid = poreVol;
    poreVapor  = zeros(Np, 1);
elseif isvector(network.dynamic.poreLiquidVolume)
    poreLiquid = network.dynamic.poreLiquidVolume;
    poreVapor  = network.dynamic.poreVaporVolume;
else
    poreLiquid = network.dynamic.poreLiquidVolume(:, end);
    poreVapor  = network.dynamic.poreVaporVolume(:,  end);
end

% Apply explicit vaporisation from queue
for k = 1:length(qPores)
    p  = qPores(k);
    dV = min(qdV(k), poreLiquid(p));
    poreLiquid(p) = poreLiquid(p) - dV;
    poreVapor(p)  = poreVol(p) - poreLiquid(p);
end

% ==========================================================================
% GEOMETRIC SYNC
% For all pores not in the queue, derive liquid/vapor state from connected
% throat orientations. A pore is liquid if any connected throat has liquid
% oriented toward it (ori == 1 on the side facing that pore).
% ==========================================================================
qSet = false(Np, 1);
if ~isempty(qPores)
    qSet(qPores) = true;
end

for p = 1:Np
    if qSet(p), continue; end

    connT = TNP(p, TNP(p,:) > 0);

    if isempty(connT)
        poreLiquid(p) = 0;
        poreVapor(p)  = poreVol(p);
        continue
    end

    isLiquidPore = false;
    for t = connT
        side = 1 + (Throats(t, 2) == p);   % 1 if p==pore_i, 2 if p==pore_j
        if ori(t, side) == 1
            isLiquidPore = true;
            break
        end
    end

    if isLiquidPore
        poreLiquid(p) = poreVol(p);
        poreVapor(p)  = 0;
    else
        poreLiquid(p) = 0;
        poreVapor(p)  = poreVol(p);
    end
end

% ==========================================================================
% STORE — overwrite current end-column
% ==========================================================================
if isempty(network.dynamic.poreLiquidVolume) || ...
        isvector(network.dynamic.poreLiquidVolume)
    network.dynamic.poreLiquidVolume = poreLiquid;
    network.dynamic.poreVaporVolume  = poreVapor;
else
    network.dynamic.poreLiquidVolume(:, end) = poreLiquid;
    network.dynamic.poreVaporVolume(:,  end) = poreVapor;
end

% Clear queue
network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];

end
function network = updatePoreVolume(network)
% updatePoreVolume
%
% TWO responsibilities:
%
%   1. EXPLICIT VAPORISATION — consumes network.dynamic.poreVaporisationQueue
%      set by updateVolume. Removes the requested liquid volume from the
%      specified pores. Used when timeStepper targets a pore directly.
%
%   2. GEOMETRIC SYNC — for all pores not in the queue, derives liquid/vapor
%      split from connected throat orientations. Since pores are volumeless
%      in the current model, pore liquid volume = poreVol if any connected
%      throat has liquid oriented toward that pore, else 0.
%
% Called by updateVolume, before updateThroatSaturation fires.
% Overwrites current end-column of poreLiquidVolume / poreVaporVolume.

Throats  = network.static.merged.Throats;
TNP      = network.static.merged.TNP;
poreVol  = network.static.merged.poreVolume;
Np       = network.static.merged.Np;

% ==========================================================================
% SAFE ORIENTATION READ
% liquidOrientation does not exist on the very first cascade call fired
% during initialiseDynamic, before computeLiquidOrientation has ever run.
% In that case all pores are liquid (fully saturated), so set them all
% to full and return — no orientation-based sync needed yet.
% ==========================================================================
if ~isfield(network.dynamic, 'liquidOrientation') || ...
        isempty(network.dynamic.liquidOrientation)

    if isempty(network.dynamic.poreLiquidVolume) || ...
            isvector(network.dynamic.poreLiquidVolume)
        network.dynamic.poreLiquidVolume = poreVol;
        network.dynamic.poreVaporVolume  = zeros(Np, 1);
    else
        network.dynamic.poreLiquidVolume(:, end) = poreVol;
        network.dynamic.poreVaporVolume(:,  end) = zeros(Np, 1);
    end

    network.dynamic.poreVaporisationQueue.poreIDs = [];
    network.dynamic.poreVaporisationQueue.dV      = [];
    return
end

% Safe read — handles both 2D (first computeLiquidOrientation call)
% and 3D (all subsequent calls)
ori_raw = network.dynamic.liquidOrientation;
if ndims(ori_raw) == 3
    ori = ori_raw(:, :, end);
else
    ori = ori_raw;
end

% ==========================================================================
% CONSUME VAPORISATION QUEUE
% ==========================================================================
if isfield(network.dynamic, 'poreVaporisationQueue') && ...
        ~isempty(network.dynamic.poreVaporisationQueue.poreIDs)
    qPores = network.dynamic.poreVaporisationQueue.poreIDs;
    qdV    = network.dynamic.poreVaporisationQueue.dV;
else
    qPores = [];
    qdV    = [];
end

% Current pore volumes
if isempty(network.dynamic.poreLiquidVolume)
    poreLiquid = poreVol;
    poreVapor  = zeros(Np, 1);
elseif isvector(network.dynamic.poreLiquidVolume)
    poreLiquid = network.dynamic.poreLiquidVolume;
    poreVapor  = network.dynamic.poreVaporVolume;
else
    poreLiquid = network.dynamic.poreLiquidVolume(:, end);
    poreVapor  = network.dynamic.poreVaporVolume(:,  end);
end

% Apply explicit vaporisation from queue
for k = 1:length(qPores)
    p  = qPores(k);
    dV = min(qdV(k), poreLiquid(p));
    poreLiquid(p) = poreLiquid(p) - dV;
    poreVapor(p)  = poreVol(p) - poreLiquid(p);
end

% ==========================================================================
% GEOMETRIC SYNC
% For all pores not in the queue, derive liquid/vapor state from connected
% throat orientations. A pore is liquid if any connected throat has liquid
% oriented toward it (ori == 1 on the side facing that pore).
% ==========================================================================
qSet = false(Np, 1);
if ~isempty(qPores)
    qSet(qPores) = true;
end

for p = 1:Np
    if qSet(p), continue; end

    connT = TNP(p, TNP(p,:) > 0);

    if isempty(connT)
        poreLiquid(p) = 0;
        poreVapor(p)  = poreVol(p);
        continue
    end

    isLiquidPore = false;
    for t = connT
        side = 1 + (Throats(t, 2) == p);   % 1 if p==pore_i, 2 if p==pore_j
        if ori(t, side) == 1
            isLiquidPore = true;
            break
        end
    end

    if isLiquidPore
        poreLiquid(p) = poreVol(p);
        poreVapor(p)  = 0;
    else
        poreLiquid(p) = 0;
        poreVapor(p)  = poreVol(p);
    end
end

% ==========================================================================
% STORE — overwrite current end-column
% ==========================================================================
if isempty(network.dynamic.poreLiquidVolume) || ...
        isvector(network.dynamic.poreLiquidVolume)
    network.dynamic.poreLiquidVolume = poreLiquid;
    network.dynamic.poreVaporVolume  = poreVapor;
else
    network.dynamic.poreLiquidVolume(:, end) = poreLiquid;
    network.dynamic.poreVaporVolume(:,  end) = poreVapor;
end

% Clear queue
network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];

end
function network = computeLiquidOrientation(network)

Throats   = network.static.merged.Throats;
throatVol = network.static.merged.throatVolume;
liquidVol = network.dynamic.liquidvolume(:, end);
Nt        = size(Throats, 1);

if ~isfield(network.dynamic, 'Pl') || isempty(network.dynamic.Pl)
    Pl = zeros(network.static.merged.Np, 1);
else
    Pl = network.dynamic.Pl(:, end);
end

% --- Compute orientation ---
liquidOrientation = zeros(Nt, 2);

for t = 1:Nt
    Vt = throatVol(t);
    if Vt == 0, continue; end

    St = liquidVol(t) / Vt;

    if St >= 1
        liquidOrientation(t, :) = [1 1];
    elseif liquidVol(t) <= Vt * 1e-10
        liquidOrientation(t, :) = [0 0];
    else
        pore_i = Throats(t, 1);
        pore_j = Throats(t, 2);
        if Pl(pore_i) >= Pl(pore_j)
            liquidOrientation(t, :) = [1 0];
        else
            liquidOrientation(t, :) = [0 1];
        end
    end
end

% --- Store as 3D history ---
if ~isfield(network.dynamic, 'liquidOrientation') || ...
        isempty(network.dynamic.liquidOrientation)
    network.dynamic.liquidOrientation = reshape(liquidOrientation, Nt, 2, 1);
else
    network.dynamic.liquidOrientation(:, :, end+1) = liquidOrientation;
end

% --- Cascade: pore volumes first (orientation now current), then saturation ---
network = updatePoreVolume(network);
network = updatePoreSaturation(network);

end