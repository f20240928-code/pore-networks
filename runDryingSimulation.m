function network = runDryingSimulation(nx, ny, nz, RH, u_air, varargin)
% runDryingSimulation  Pore-network drying simulation timestepper.
%
% USAGE
%   network = runDryingSimulation(nx, ny, nz, RH, u_air)
%   network = runDryingSimulation(nx, ny, nz, RH, u_air, 'Name', Value, ...)
%
% REQUIRED INPUTS
%   nx, ny, nz  : porous block grid dimensions
%   RH          : ambient relative humidity (0-1)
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
% OUTER LOOP — FOUR STEPS PER TIMESTEP
% =====================================
%   ① phaseClusterFinder   — cluster topology from CURRENT saturation
%   ② computePvStar        — Kelvin-corrected Pv* per throat radius
%   ③ evaporationRateCalculator — Mdot at all meniscus throats
%   ④ invasionPercolation  — MM/SM/ST selection + dt + updateVolume
%
%   Step ④ (updateVolume) fires the full internal cascade:
%
%       updateThroatSaturation
%         └─ computeLiquidOrientation
%               └─ updatePoreVolume
%                     └─ updatePoreSaturation
%                           └─ updateConductances
%                                 └─ phaseClusterFinder  (inner)
%                                       └─ solveVaporPressure
%                                             └─ solveLiquidPressure
%
%   CRITICAL: vaporFluxCalculator is NOT called in the outer loop.
%   Vapour fluxes are computed inside evaporationRateCalculator using the
%   Pv field that was solved at the END of the PREVIOUS timestep's cascade.
%   Calling vaporFluxCalculator separately would double-count and corrupt
%   poreVaporVolume.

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
%     initialiseDynamic ends with phaseClusterFinder + solveVaporPressure
%     so the pressure fields are already valid at t = 0.
% =========================================================================
if opt.verbose
    fprintf('\n+------------------------------------------+\n');
    fprintf('|   Pore-Network Drying Simulation         |\n');
    fprintf('+------------------------------------------+\n');
    fprintf('|  Grid : %3d x %3d x %3d                  |\n', nx, ny, nz);
    fprintf('|  RH   : %.2f    u_air : %.4f m/s       |\n', RH, u_air);
    fprintf('+------------------------------------------+\n\n');
end

network = initialiseDynamic(nx, ny, nz, RH, u_air);

Nt_p = network.static.merged.Nt_p;

% =========================================================================
% 2.  LIVE PLOT
% =========================================================================
if opt.plotLive
    hFig  = figure('Name', 'Drying simulation - live', ...
                   'Color', [0.10 0.10 0.12], 'NumberTitle', 'off');
    hAx   = axes(hFig, 'Color', [0.10 0.10 0.12], ...
                 'XColor', [0.80 0.80 0.80], 'YColor', [0.80 0.80 0.80]);
    hLine = plot(hAx, NaN, NaN, '-', 'Color', [0.25 0.72 1.0], 'LineWidth', 1.8);
    xlabel(hAx, 'Time (s)');
    ylabel(hAx, 'Mean throat S (-)');
    title(hAx,  'Pore-network drying', 'FontSize', 13);
    ylim(hAx, [0 1.05]);
    grid(hAx, 'on');
    drawnow;
end

% =========================================================================
% 3.  MAIN TIME LOOP
% =========================================================================
t_now = 0;
step  = 0;

while t_now < opt.tMax

    step = step + 1;

    % ------------------------------------------------------------------
    % STEP ①  PHASE DETECTION
    % Refreshes cluster topology and all phase flags from the saturation
    % field that was left by the PREVIOUS cascade (or by initialisation).
    % ------------------------------------------------------------------
    network = phaseClusterFinder(network);

    % ------------------------------------------------------------------
    % STEP ②  KELVIN CORRECTION
    % Updates Pv_star(t) = Psat * exp(-KelvinConst / r(t))
    % for all partial and interface throats.
    % ------------------------------------------------------------------
    network = computePvStar(network);

    % ------------------------------------------------------------------
    % STEP ③  EVAPORATION RATES
    % Uses Pv and Pl from the END of the previous cascade.
    % These are up-to-date: the cascade always ends with solveLiquidPressure.
    % ------------------------------------------------------------------
    isPartial_now    = network.dynamic.phase.isPartial;
    isInterface_now  = network.dynamic.phase.isInterface;
    interfaceThroats = find(isPartial_now | isInterface_now);

    % Pores currently scheduled for vaporisation (queue cleared each step)
    interfacePores = network.dynamic.poreVaporisationQueue.poreIDs;
    if isempty(interfacePores)
        interfacePores = [];
    end

    evapResult = evaporationRateCalculator(network, interfaceThroats, interfacePores);

    % ------------------------------------------------------------------
    % STEP ④  INVASION PERCOLATION
    % Selects MM/SM/ST, computes dt_invasion, calls updateVolume ONCE.
    % updateVolume fires the full cascade (including pressure solvers).
    % After this call:
    %   - saturation, orientation, pore volumes are updated
    %   - cluster topology is refreshed (phaseClusterFinder inside cascade)
    %   - Pv and Pl fields are solved for the NEW saturation state
    % ------------------------------------------------------------------
    network = invasionPercolation(network, evapResult);

    dt = network.dynamic.dt_invasion;

    % Guard: nothing happening → use dtMax to avoid infinite loop
    if dt <= 0 || ~isfinite(dt)
        dt = opt.dtMax;
    end

    % Clamp to user bounds
    dt = max(dt, opt.dtMin);
    dt = min(dt, opt.dtMax);

    % ------------------------------------------------------------------
    % STEP ⑤  ADVANCE TIME
    % ------------------------------------------------------------------
    t_now = t_now + dt;

    % ------------------------------------------------------------------
    % STEP ⑥  DIAGNOSTICS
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
    % STEP ⑦  CONSOLE OUTPUT
    % ------------------------------------------------------------------
    if opt.verbose && (mod(step, 10) == 0 || step == 1)
        fprintf('Step %5d | t = %8.3f s | dt = %8.3e s | S = %.4f | LiqClust = %3d | MM = %3d\n', ...
                step, t_now, dt, S_mean, nc_liq, nMM);
    end

    % ------------------------------------------------------------------
    % STEP ⑧  LIVE PLOT
    % ------------------------------------------------------------------
    if opt.plotLive && mod(step, 5) == 0
        set(hLine, 'XData', network.dynamic.history.time, ...
                   'YData', network.dynamic.history.S_mean);
        xlim(hAx, [0, max(t_now * 1.1, 1)]);
        drawnow limitrate;
    end

    % ------------------------------------------------------------------
    % STEP ⑨  SNAPSHOT SAVE
    % ------------------------------------------------------------------
    if ~isempty(opt.savePath) && mod(step, opt.saveInterval) == 0
        fname = fullfile(opt.savePath, sprintf('snapshot_%06d.mat', step));
        save(fname, 'network', '-v7.3');
        if opt.verbose
            fprintf('  [snapshot saved -> %s]\n', fname);
        end
    end

    % ------------------------------------------------------------------
    % STEP ⑩  TERMINATION CHECKS
    % ------------------------------------------------------------------
    if S_mean < opt.dryThreshold
        if opt.verbose
            fprintf('\n  Domain dried out (S = %.5f).  Stopping.\n', S_mean);
        end
        break
    end

    if Mdot_all <= 0 && step > 5
        if opt.verbose
            fprintf('\n  No active evaporation.  Stopping.\n');
        end
        break
    end

end  % while

% =========================================================================
% 4.  WRAP-UP
% =========================================================================
if opt.verbose
    fprintf('\n------------------------------------------\n');
    fprintf('  Simulation complete.\n');
    fprintf('  Total steps  : %d\n',   step);
    fprintf('  Simulated t  : %.3f s\n', t_now);
    fprintf('  Final S_mean : %.5f\n', ...
            mean(network.dynamic.throatsaturations(1:Nt_p, end)));
    fprintf('------------------------------------------\n\n');
end

if opt.plotLive
    set(hLine, 'XData', network.dynamic.history.time, ...
               'YData', network.dynamic.history.S_mean);
    drawnow;
end

end