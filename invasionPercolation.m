function network = invasionPercolation(network, evapResult)
% invasionPercolation  Non-viscous invasion percolation per liquid cluster.
%
% Implements Section 3.2.2.3 / Chapter 4.2 of the thesis.
%
% ROLE IN THE CASCADE
% -------------------
%   Called by runDryingSimulation AFTER evaporationRateCalculator.
%   Determines the controlling (MM) throat for each liquid cluster,
%   computes the global timestep dt_invasion, then drains the MM throat
%   (and any isolated single throats) via ONE call to updateVolume.
%
%   updateVolume fires the full cascade automatically:
%
%     updateVolume
%       └─ updateThroatSaturation
%             └─ computeLiquidOrientation
%                   └─ updatePoreVolume
%                         └─ updatePoreSaturation
%                               └─ updateConductances
%                                     └─ phaseClusterFinder
%                                           └─ solveVaporPressure
%                                                 └─ solveLiquidPressure
%
%   invasionPercolation does NOT call any solver directly.
%   It does NOT write to liquidvolume, throatsaturations, Pv, or Pl.
%
% ALGORITHM
% ---------
%   For each evaporating liquid cluster K:
%     Step 2 — sum Mdot across all interfacial throats of K.
%     Step 3 — MM = argmax(Pl at the liquid-side pore) over interfacial
%              throats.  (Highest Pl = lowest Pc = widest meniscus, Eq.4.26)
%     Step 4 — dt_m,nc = rho_l * S_MM * V_MM / Mdot_K   (Eq.4.27)
%
%   For isolated single throats ST:
%     Step 5 — dt_m,ns = rho_l * S_ns * V_ns / Mdot_ns   (Eq.4.28)
%
%   dt_global = min(all dt_m).
%   Only MM and ST throats are drained this step.
%   SM throats (fed by capillary pumping from MM) are left unchanged.
%
% INPUTS
%   network    : struct — post phaseClusterFinder + pressure solvers
%   evapResult : struct — from evaporationRateCalculator(network, tIDs, pIDs)
%
% OUTPUT
%   network.dynamic.dt_invasion      — scalar timestep [s]
%   network.dynamic.phase.throatRole — Nt×1  (0=none, 1=MM, 2=SM, 3=ST)
%   network.dynamic.invasionLog      — appended event record

% =========================================================================
% UNPACK
% =========================================================================
Throats   = network.static.merged.Throats;
Nt        = network.static.merged.Nt;
throatVol = network.static.merged.throatVolume;

rho_l = network.dynamic.physThermo.rho_l;

% Read latest liquid volumes and saturations (written by cascade)
liquidVol = network.dynamic.liquidvolume(:, end);

if isfield(network.dynamic, 'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:, end);
else
    throatS = liquidVol ./ throatVol;
end

% Liquid pressure (written by solveLiquidPressure in cascade)
if isempty(network.dynamic.Pl)
    Pl = zeros(network.static.merged.Np, 1);
else
    Pl = network.dynamic.Pl(:, end);
end

% Phase flags — current after last phaseClusterFinder call (inside cascade)
isPartial     = network.dynamic.phase.isPartial;
isInterface   = network.dynamic.phase.isInterface;
isInterfacial = isPartial | isInterface;

% Cluster data
clusters      = network.dynamic.liquidClusters.Clusters;
numClusters   = network.dynamic.liquidClusters.numberOfClusters;
singleThroats = network.dynamic.liquidClusters.isolatedThroats;

% Build Mdot lookup from evapResult
Mdot_throat = zeros(Nt, 1);
for k = 1:numel(evapResult.throats)
    rec = evapResult.throats(k);
    if rec.id > 0 && rec.active
        Mdot_throat(rec.id) = rec.Mdot;
    end
end

% =========================================================================
% INITIALISE OUTPUTS
% =========================================================================
throatRole = zeros(Nt, 1);   % 0=none | 1=MM | 2=SM | 3=ST

defaultRec = struct('clusterID', 0, 'evaporating', false, ...
                    'MM_throat', 0, 'SM_throats', [], ...
                    'Mdot_total', 0, 'dt_m', inf);
if numClusters > 0
    clusterInvasion = repmat(defaultRec, numClusters, 1);
else
    clusterInvasion = defaultRec;
end

% =========================================================================
% STEPS 2-4 — PER CLUSTER
% =========================================================================
for nc = 1:numClusters

    cid      = clusters{nc}.ID;
    bThroats = clusters{nc}.BoundaryThroats;

    % Only boundary throats that have an active meniscus
    ifThroats = bThroats(isInterfacial(bThroats));

    clusterInvasion(nc).clusterID = cid;

    if isempty(ifThroats)
        clusterInvasion(nc).evaporating = false;
        continue
    end

    % Step 2: total evaporation rate for this cluster
    Mdot_cluster = sum(Mdot_throat(ifThroats));
    clusterInvasion(nc).Mdot_total = Mdot_cluster;

    if Mdot_cluster <= 0
        clusterInvasion(nc).evaporating = false;
        continue
    end
    clusterInvasion(nc).evaporating = true;

    % Step 3: MM throat — highest Pl on the liquid side (Eq.4.26)
    Pl_if = zeros(numel(ifThroats), 1);
    for k = 1:numel(ifThroats)
        t = ifThroats(k);
        % max() selects the liquid-side pore (solveLiquidPressure embeds
        % the capillary jump, so the liquid-side value is always higher)
        Pl_if(k) = max(Pl(Throats(t, 1)), Pl(Throats(t, 2)));
    end

    [~, idx_MM] = max(Pl_if);
    t_MM = ifThroats(idx_MM);

    clusterInvasion(nc).MM_throat  = t_MM;
    clusterInvasion(nc).SM_throats = ifThroats(ifThroats ~= t_MM);

    throatRole(t_MM)                           = 1;   % MM
    throatRole(clusterInvasion(nc).SM_throats) = 2;   % SM

    % Step 4: cluster timestep (Eq.4.27)
    S_MM = throatS(t_MM);
    V_MM = liquidVol(t_MM);

    if S_MM > 0 && V_MM > 0
        clusterInvasion(nc).dt_m = rho_l * S_MM * V_MM / Mdot_cluster;
    else
        clusterInvasion(nc).dt_m = inf;   % MM already empty
    end
end

% =========================================================================
% STEP 5 — ISOLATED (SINGLE) THROATS  (Eq.4.28)
% =========================================================================
nST = numel(singleThroats);
defaultST = struct('throatID', 0, 'Mdot', 0, 'dt_m', inf);
stInvasion = repmat(defaultST, max(nST, 1), 1);

for k = 1:nST
    ns      = singleThroats(k);
    Mdot_ns = Mdot_throat(ns);
    stInvasion(k).throatID = ns;
    stInvasion(k).Mdot     = Mdot_ns;

    if Mdot_ns > 0 && throatS(ns) > 0 && liquidVol(ns) > 0
        stInvasion(k).dt_m = rho_l * throatS(ns) * liquidVol(ns) / Mdot_ns;
        throatRole(ns) = 3;   % ST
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
% DRAIN VIA updateVolume  (fires full cascade — ONE call only)
%
% Only MM and ST throats are drained.
% SM throats are fed by capillary pumping from MM — do NOT drain them.
%
% dV_MM = (Mdot_cluster / rho_l) * dt_global
% dV_ST = (Mdot_ns      / rho_l) * dt_global
% =========================================================================
if dt_global > 0

    drain_ids = zeros(numClusters + nST, 1);
    drain_dV  = zeros(numClusters + nST, 1);
    nDrain    = 0;

    % MM throats (one per cluster)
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

    % Isolated single throats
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
        % ONE call → ONE new time column → cascade fires exactly once.
        % Do NOT call any solver before or after this call in this function.
        network = updateVolume(network, drain_ids, drain_dV, [], []);
    end
end

% =========================================================================
% LOG AND EXPOSE RESULTS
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