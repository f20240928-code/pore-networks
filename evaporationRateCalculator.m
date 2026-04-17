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