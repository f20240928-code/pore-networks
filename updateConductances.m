function network = updateConductances(network)
% updateConductances  Recompute diffusive throat conductances and continue
%                     the cascade into the pressure solvers.
%
% POSITION IN THE CASCADE
% -----------------------
%   updateVolume
%     └─ updateThroatSaturation
%           └─ computeLiquidOrientation
%                 └─ updatePoreVolume
%                       └─ updatePoreSaturation
%                             └─ updateConductances      ← THIS FILE
%                                   └─ phaseClusterFinder
%                                         └─ solveVaporPressure
%                                               └─ solveLiquidPressure
%
% CONDUCTANCE MODEL
% -----------------
% The diffusive conductance of throat t (used by solveVaporPressure) is:
%
%   g_t = (A_t * D_v / L_t) * (Pg * Mv / (R * T))
%
% For vapour-path throats (interface, dry-liquid, boundary) the conductance
% is the full geometric value above.
%
% For PARTIALLY filled porous throats (0 < S < 1) the effective diffusion
% length through the liquid meniscus is negligible compared to the vapour
% column, so we keep the same geometric conductance.  This is consistent
% with using the log-transform BC at the meniscus in solveVaporPressure.
%
% Fully liquid porous throats have ZERO diffusive conductance (sealed).
%
% The result is stored in network.dynamic.diffusiveConductance.
% It is consumed directly by solveVaporPressure via throatArea / throatLength
% (the solver recomputes g_ij inline), so this field is primarily for
% diagnostics and updateVaporVolume.

% =========================================================================
% EXTRACT
% =========================================================================
A    = network.static.merged.throatArea;
L    = network.static.merged.throatLength;
phys = network.dynamic.physThermo;
Nt   = network.static.merged.Nt;

Pg   = phys.Pg;
Mv   = phys.Mv;
R    = phys.R;
Tavg = phys.Tavg;
D_v  = phys.diffusivity;

% Current saturation
if isfield(network.dynamic, 'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:, end);
else
    throatS = network.dynamic.liquidvolume(:, end) ./ ...
              network.static.merged.throatVolume;
end

tol_S = 1e-10;

% =========================================================================
% FULL GEOMETRIC CONDUCTANCE (all throats)
% =========================================================================
g_full = (A .* D_v ./ L) .* (Pg * Mv / (R * Tavg));

% =========================================================================
% ZERO OUT FULLY LIQUID POROUS THROATS
% =========================================================================
Nt_p = network.static.merged.Nt_p;

g_eff = g_full;
for t = 1:Nt_p
    if throatS(t) >= 1 - tol_S
        g_eff(t) = 0;
    end
end

% =========================================================================
% STORE
% =========================================================================
network.dynamic.diffusiveConductance = g_eff;

% =========================================================================
% CASCADE: re-detect clusters, then solve pressures
%
% phaseClusterFinder MUST be called here (not in the outer time loop only)
% because saturation just changed inside updateVolume — the cluster topology
% may have changed and solveVaporPressure depends on vaporClusters being
% current.
% =========================================================================
network = phaseClusterFinder(network);
network = solveVaporPressure(network);   % also calls solveLiquidPressure

end