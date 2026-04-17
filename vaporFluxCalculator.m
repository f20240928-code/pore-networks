function network = vaporFluxCalculator(network, dt)
% vaporFluxCalculator  Compute and integrate vapour mass fluxes.
%
% -------------------------------------------------------------------------
% WARNING — DIAGNOSTIC / POST-PROCESSING USE ONLY
% -------------------------------------------------------------------------
% This function is NOT part of the invasion-percolation cascade.
% It must NOT be called inside runDryingSimulation's main loop.
%
% The cascade path for vapour transport is:
%   invasionPercolation → updateVolume → ... → solveVaporPressure
%
% Calling vaporFluxCalculator inside the loop would:
%   (a) independently modify poreVaporVolume, conflicting with updateVolume
%   (b) advance pore vapour state without firing the cascade
%   (c) produce double-counted or inconsistent saturation fields
%
% VALID USES
%   - Post-processing to visualise flux maps at a saved time step.
%   - Unit tests that verify the flux magnitude against analytic solutions.
%   - Any context where 'dt' is purely for diagnostic scaling.
%
% To use, call AFTER the simulation has finished (or on a saved snapshot):
%   network = vaporFluxCalculator(network, dt_snapshot);
% -------------------------------------------------------------------------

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
    u_air = phys.u_air;

    % Latest Pv field (from solveVaporPressure in the cascade)
    Pv = network.dynamic.Pv(:, end);

    % Log-transform
    u = log(max(Pg - Pv, 1e-12));

    % Base diffusive conductance
    gij = (Aij .* D_v ./ Lij) .* (Pg * Mv / (R * Tavg));

    % Phase masks
    isInterface = network.dynamic.phase.isInterface;
    isVapor     = (network.dynamic.phase.throatLabel == -2);

    isVaporPath = ...
        isInterface | ...
        network.dynamic.phase.isDryLiquid | ...
        network.dynamic.phase.isPartial | ...
        isVapor;

    % Velocity (advective) enhancement on interface and boundary throats
    Pe = u_air .* Lij ./ D_v;
    Pe = min(max(Pe, 0), 10);

    alpha = 0.2;
    velocityFactor = ones(Nt, 1);
    velocityFactor(isInterface | isVapor) = ...
        1 + alpha * Pe(isInterface | isVapor);

    gij_eff = gij .* velocityFactor;

    % =====================================================================
    % FLUX COMPUTATION
    % =====================================================================
    Mdot = zeros(Nt, 1);

    for t = 1:Nt
        if ~isVaporPath(t), continue; end
        i = Throats(t, 1);
        j = Throats(t, 2);
        Mdot(t) = -gij_eff(t) * (u(i) - u(j));
    end

    network.dynamic.vaporFlux_throat = Mdot;

    % =====================================================================
    % DIAGNOSTIC VOLUME INTEGRATION (does NOT trigger the cascade)
    % =====================================================================
    if nargin >= 2 && ~isempty(dt) && dt > 0
        network = updateVaporVolume(network, dt);
    end

end

% =========================================================================
% LOCAL HELPER — updates poreVaporVolume without triggering the cascade
% =========================================================================
function network = updateVaporVolume(network, dt)

    Throats = network.static.merged.Throats;
    Nt      = network.static.merged.Nt;
    Np      = network.static.merged.Np;

    Mdot = network.dynamic.vaporFlux_throat;

    Vv = network.dynamic.poreVaporVolume;
    if ~isvector(Vv)
        Vv = Vv(:, end);
    end

    dV = zeros(Np, 1);

    for t = 1:Nt
        flux = Mdot(t);
        if flux == 0, continue; end
        i = Throats(t, 1);
        j = Throats(t, 2);
        dV(i) = dV(i) - flux;
        dV(j) = dV(j) + flux;
    end

    Vv = Vv + dV * dt;
    Vv = max(Vv, 0);

    poreVol = network.static.merged.poreVolume;
    Vv = min(Vv, poreVol);

    if isvector(network.dynamic.poreVaporVolume)
        network.dynamic.poreVaporVolume = Vv;
    else
        network.dynamic.poreVaporVolume(:, end) = Vv;
    end

end