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