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