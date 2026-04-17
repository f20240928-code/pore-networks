function network = timeStepper(nx, ny, nz, RH, v, maxSteps, totalTimelimit)
% timeStepper
%
% Entry point for the full drying simulation.
%
% INPUTS:
%   nx, ny, nz      — network dimensions
%   RH              — relative humidity [0-1]
%   v               — air velocity [m/s]
%   maxSteps        — maximum invasion steps
%   totalTimelimit  — wall-clock time limit [s]
%
% ALGORITHM PER STEP:
%   1.  Cluster detection (phaseClusterFinder)
%   2.  Classify clusters — evaporating if sum(Mdot_boundary) > 0
%   3.  Per evaporating cluster: MM throat = max(Pl) among active
%       boundary throats (Eq. 4.26)
%   4.  dt per cluster (Eq. 4.27): rho_l * S_MM * V_MM / totalFlux
%   5.  dt per isolated throat (Eq. 4.28): rho_l * S * V / Mdot
%   6.  Global dt = min over all candidates
%   7.  Volume removal from MM throats and isolated throats
%   8.  Cascade: updateVolume → updatePoreVolume →
%       updateThroatSaturation → computeLiquidOrientation →
%       updatePoreSaturation → updateConductances →
%       solveVaporPressure → solveLiquidPressure
%   9.  Conditional cluster refresh (only if critical throat emptied)
%  10.  Append history + log

% ==========================================================================
% INITIALISE
% ==========================================================================
network = initialiseDynamic(nx, ny, nz, RH, v);

rho_l = network.dynamic.physThermo.rho_l;

% Vaporisation queue — consumed by updatePoreVolume inside cascade
network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];

% Read index boundaries from mergeGeometry — no hardcoding
Throats        = network.static.merged.Throats;
throatVolume   = network.static.merged.throatVolume;
VAPOR_PORE_MIN = network.static.merged.vaporPoreStart;

% Total pore volume = sum of all porous throat volumes at t=0
% (pores are volumeless — all liquid lives in throats)
totalPoreVolume = sum(network.dynamic.liquidvolume(:, 1));
if totalPoreVolume <= 0
    error('timeStepper: totalPoreVolume is zero or negative.')
end

% ==========================================================================
% LOGS — index 1 is the t=0 anchor point
% ==========================================================================
network.dynamic.timeLog.time          = 0;
network.dynamic.timeLog.dt            = 0;
network.dynamic.timeLog.numClusters   = 0;
network.dynamic.timeLog.numIsolated   = 0;
network.dynamic.timeLog.totalLiquid   = totalPoreVolume;
network.dynamic.timeLog.dryingRate    = 0;
network.dynamic.timeLog.saturation    = 1.0;

cumulativeTime = 0;

fprintf('\n================ TIME STEPPER STARTED ================\n')
fprintf('Network          : %dx%dx%d\n', nx, ny, nz)
fprintf('RH               : %.2f\n', RH)
fprintf('Air velocity     : %.2f m/s\n', v)
fprintf('Total pore vol   : %.4e m³\n', totalPoreVolume)
fprintf('Max steps        : %d\n', maxSteps)
fprintf('Time limit       : %.4e s\n\n', totalTimelimit)

for step = 1:maxSteps

    % ======================================================================
    % STOP CONDITIONS
    % ======================================================================
    totalLiquid = sum(network.dynamic.liquidvolume(:, end));

    if totalLiquid <= 0
        fprintf('Step %d: No liquid remaining. Simulation complete.\n', step)
        break
    end

    if cumulativeTime >= totalTimelimit
        fprintf('Step %d: Time limit reached.\n', step)
        break
    end

    % ======================================================================
    % STEP 1: CLUSTER DETECTION
    % Writes: liquidClusters (Clusters, isolatedThroats, numberOfClusters)
    %         phase flags (isInterface, isDryLiquid, isLiquid, throatLabel)
    % ======================================================================
    network = phaseClusterFinder(network);

    numClusters     = network.dynamic.liquidClusters.numberOfClusters;
    isolatedThroats = network.dynamic.liquidClusters.isolatedThroats;
    Clusters        = network.dynamic.liquidClusters.Clusters;

    % ======================================================================
    % STEP 2: READ CURRENT STATE
    % ======================================================================
    Pl        = network.dynamic.Pl(:, end);        % Np x 1
    liquidVol = network.dynamic.liquidvolume(:, end); % Nt x 1
    throatS   = network.dynamic.throatsaturations(:, end); % Nt x 1

    cand_throatID = [];
    cand_flux     = [];
    cand_S        = [];
    totalNetFlux  = 0;

   % ======================================================================
% STEP 3: PER-CLUSTER MM THROAT SELECTION (FINAL CORRECT VERSION)
% ======================================================================
for cid = 1:numClusters

    bThroats = Clusters{cid}.BoundaryThroats;
    if isempty(bThroats), continue; end

    % ----------------------------------------------------------
    % Evaporation rates on boundary throats
    % ----------------------------------------------------------
    eResult   = evaporationRateCalculator(network, bThroats, []);
    bMdots    = [eResult.throats.Mdot];
    bActive   = logical([eResult.throats.active]);

    totalFlux = sum(bMdots(bActive));

    % Skip non-evaporating cluster (correct physics)
    if totalFlux <= 0, continue; end

    totalNetFlux = totalNetFlux + totalFlux;

    % ----------------------------------------------------------
    % MM SELECTION (Eq. 4.26)
    % Select ONLY from evaporating throats
    % ----------------------------------------------------------
    activeThroats = bThroats(bActive);

    best_tid = -1;
    best_Pl  = -inf;

    for k = 1:length(activeThroats)

        t = activeThroats(k);

        pi_ = Throats(t, 1);
        pj_ = Throats(t, 2);

        % Only consider liquid-side pores
        Pl_i = 0; 
        Pl_j = 0;

        if pi_ < VAPOR_PORE_MIN
            Pl_i = Pl(pi_);
        end
        if pj_ < VAPOR_PORE_MIN
            Pl_j = Pl(pj_);
        end

        % Eq. (4.26): max liquid pressure
        Pl_t = max(Pl_i, Pl_j);

        if Pl_t > best_Pl
            best_Pl  = Pl_t;
            best_tid = t;
        end
    end

    % ----------------------------------------------------------
    % VALIDATION
    % ----------------------------------------------------------
    if best_tid == -1, continue; end

    S_MM = throatS(best_tid);
    V_MM = liquidVol(best_tid);

    if S_MM <= 0 || V_MM <= 0, continue; end

    % ----------------------------------------------------------
    % STORE FOR GLOBAL SELECTION
    % ----------------------------------------------------------
    cand_throatID(end+1) = best_tid;   %#ok<AGROW>
    cand_flux(end+1)     = totalFlux;  %#ok<AGROW>
    cand_S(end+1)        = S_MM;       %#ok<AGROW>

end

    % ======================================================================
    % STEP 4: ISOLATED THROATS (Eq. 4.28)
    % ======================================================================
    if ~isempty(isolatedThroats)

        isoResult = evaporationRateCalculator(network, isolatedThroats, []);

        for k = 1:length(isolatedThroats)
            ir = isoResult.throats(k);
            if ~ir.active, continue; end

            totalNetFlux         = totalNetFlux + ir.Mdot;
            cand_throatID(end+1) = ir.id;          %#ok<AGROW>
            cand_flux(end+1)     = ir.Mdot;        %#ok<AGROW>
            cand_S(end+1)        = throatS(ir.id); %#ok<AGROW>
        end
    end

    if isempty(cand_throatID)
        fprintf('Step %d: No active evaporation. Stopping.\n', step)
        break
    end

   % ======================================================================
% STEP 5: GLOBAL dt (STRICTLY Eq. 4.27 COMPLIANT)
% ======================================================================

n = length(cand_throatID);

if n == 0
    % No evaporating clusters → nothing to advance
    dt = totalTimelimit - cumulativeTime;
    criticalThroat = -1;
    return;
end

dt_candidates = zeros(1, n);

for i = 1:n

    t_MM = cand_throatID(i);

    V_MM = liquidVol(t_MM);
    S_MM = cand_S(i);

    % total cluster evaporation rate (Σ_K Mdot_ev,K)
    flux_cluster = cand_flux(i);

    % Eq. (4.27)
    dt_candidates(i) = rho_l * S_MM * V_MM / flux_cluster;

end

% ----------------------------------------------------------------------
% GLOBAL dt = minimum over clusters
% ----------------------------------------------------------------------
[dt_global, idx_min] = min(dt_candidates);

% ----------------------------------------------------------------------
% NUMERICAL SAFETY (robust handling)
% ----------------------------------------------------------------------
if isnan(dt_global) || isinf(dt_global) || dt_global <= 0 || dt_global < 1e-20

    stuck = cand_throatID(idx_min);

    fprintf('Step %d: dt=%.3e — throat %d stuck, forcing empty.\n', ...
        step, dt_global, stuck)

    % Force empty MM throat (physically consistent fallback)
    network.dynamic.liquidvolume(stuck, end) = 0;
    network.dynamic.vaporvolume(stuck,  end) = throatVolume(stuck);

    % Cascade update
    network = updateVolume(network, [], [], [], []);
    network = phaseClusterFinder(network);

    continue   % skip this timestep

end

% ----------------------------------------------------------------------
% APPLY dt
% ----------------------------------------------------------------------
dt = min(dt_global, totalTimelimit - cumulativeTime);

criticalThroat = cand_throatID(idx_min);

% ----------------------------------------------------------------------
% RECORD HISTORY
% ----------------------------------------------------------------------
if ~isfield(network.dynamic, 'criticalHistory') || ...
        isempty(network.dynamic.criticalHistory)

    network.dynamic.criticalHistory = criticalThroat;

else
    network.dynamic.criticalHistory(end+1) = criticalThroat;

end
    % ======================================================================
    % STEP 6: COMPUTE dV PER CANDIDATE
    % MM throat absorbs entire cluster flux (non-viscous assumption).
    % Isolated throats drain at their own flux.
    % Floor: if residual after drain is negligible, drain completely
    % to prevent near-zero limbo on the next step.
    % ======================================================================
    throatIDs_upd = [];
    deltaVs_upd   = [];

    for i = 1:n
        tid   = cand_throatID(i);
        avail = liquidVol(tid);
        dV    = cand_flux(i) * dt / rho_l;
        dV    = min(dV, avail);

        % Force exact zero if residual is negligible
        if (avail - dV) < throatVolume(tid) * 1e-10
            dV = avail;
        end

        if dV > 0
            throatIDs_upd(end+1) = tid; %#ok<AGROW>
            deltaVs_upd(end+1)   = dV;  %#ok<AGROW>
        end
    end

    % ======================================================================
    % STEP 7: FIRE CASCADE
    % updateVolume(throats + pores) →
    %   updatePoreVolume →
    %   updateThroatSaturation →
    %   computeLiquidOrientation →
    %   updatePoreSaturation →
    %   updateConductances →
    %   solveVaporPressure →
    %   solveLiquidPressure
    %
    % poreIDs/dV_pore are empty — no direct pore vaporisation this step.
    % All pore volume changes are handled geometrically by updatePoreVolume.
    % ======================================================================
    network = updateVolume(network, throatIDs_upd, deltaVs_upd, [], []);

    % ======================================================================
    % STEP 8: CONDITIONAL CLUSTER REFRESH
    % The cascade inside updateVolume ends at solveLiquidPressure which
    % contains a staleness guard that rebuilds clusters if needed.
    % Here we do a final rebuild only if the critical throat fully emptied,
    % since that is the only event that changes cluster topology visibly
    % at the start of the next step.
    % ======================================================================
    if network.dynamic.liquidvolume(criticalThroat, end) <= 0
        network = phaseClusterFinder(network);
    end

    % ======================================================================
    % STEP 9: APPEND HISTORY COLUMNS
    % updateVolume overwrites the current end-column.
    % timeStepper owns the append — one new column per real step.
    % ======================================================================
    cumulativeTime = cumulativeTime + dt;

    network.dynamic.liquidvolume(:,     end+1) = ...
        network.dynamic.liquidvolume(:,     end);
    network.dynamic.vaporvolume(:,      end+1) = ...
        network.dynamic.vaporvolume(:,      end);
    network.dynamic.poreLiquidVolume(:, end+1) = ...
        network.dynamic.poreLiquidVolume(:, end);
    network.dynamic.poreVaporVolume(:,  end+1) = ...
        network.dynamic.poreVaporVolume(:,  end);

    % ======================================================================
    % STEP 10: LOG
    % ======================================================================
    totalLiquidAfter = sum(network.dynamic.liquidvolume(:, end));
    dryingRate       = totalNetFlux / rho_l;   % [m³/s]
    saturation       = totalLiquidAfter / totalPoreVolume;

    network.dynamic.timeLog.time(end+1)        = cumulativeTime;
    network.dynamic.timeLog.dt(end+1)          = dt;
    network.dynamic.timeLog.numClusters(end+1) = numClusters;
    network.dynamic.timeLog.numIsolated(end+1) = length(isolatedThroats);
    network.dynamic.timeLog.totalLiquid(end+1) = totalLiquidAfter;
    network.dynamic.timeLog.dryingRate(end+1)  = dryingRate;
    network.dynamic.timeLog.saturation(end+1)  = saturation;

    fprintf('Step %4d | t=%.3e | dt=%.3e | S=%.4f | R=%.3e | Cl=%d | Iso=%d | crit=%d\n', ...
        step, cumulativeTime, dt, saturation, dryingRate, ...
        numClusters, length(isolatedThroats), criticalThroat)

end

% ==========================================================================
% SUMMARY
% ==========================================================================
finalS = sum(network.dynamic.liquidvolume(:,end)) / totalPoreVolume;

fprintf('\n================ SIMULATION COMPLETE ================\n')
fprintf('Steps completed  : %d\n', length(network.dynamic.timeLog.time)-1)
fprintf('Simulated time   : %.4e s\n', cumulativeTime)
fprintf('Final saturation : %.4f\n', finalS)
fprintf('======================================================\n\n')

plotDryingCurve(network.dynamic.timeLog)

end