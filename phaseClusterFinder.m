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