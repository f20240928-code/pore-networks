function network = solveVaporPressure(network)
% solveVaporPressure  Steady-state vapour diffusion via log-transform.
%
% Implements Eq. (4.17-4.25) of the thesis.
%
% Log-transform: u_i = ln(Pg - Pv_i)
%
% Boundary conditions
% -------------------
%   At a PARTIAL throat  (0 < S < 1, meniscus inside porous block):
%       u_j = ln(Pg - Pv_star(t))
%   where Pv_star is the Kelvin-corrected equilibrium vapour pressure
%   computed by computePvStar for throat t.
%
%   At the OPEN surface (boundary-block pores on the far face):
%       u_j = ln(Pg - Pv_inf)
%
% Only the largest connected vapour cluster is used for the solve
% (typically one cluster once drying starts).  Liquid-block pores are
% assigned Pv = Psat after the solve.

% =========================================================================
% UNPACK
% =========================================================================
Throats       = network.static.merged.Throats;
TNP           = network.static.merged.TNP;
Np            = network.static.merged.Np;
Np_porous     = network.static.porous.Np;
VAPOR_PORE_MIN = network.static.merged.vaporPoreStart;

Aij = network.static.merged.throatArea;
Lij = network.static.merged.throatLength;

phys   = network.dynamic.physThermo;
Pg     = phys.Pg;
Mv     = phys.Mv;
R      = phys.R;
Tavg   = phys.Tavg;
Psat   = phys.P_sat;
Pv_inf = phys.Pv_inf;
D_v    = phys.diffusivity;

% Kelvin-corrected equilibrium Pv at each throat (computed by computePvStar)
% Falls back to Psat if not yet computed.
if isfield(phys, 'Pv_star') && ~isempty(phys.Pv_star)
    Pv_star = phys.Pv_star;
else
    Pv_star = Psat * ones(network.static.merged.Nt, 1);
end

% Current throat saturations
if isfield(network.dynamic, 'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:, end);
else
    throatS = network.dynamic.liquidvolume(:, end) ./ ...
              network.static.merged.throatVolume;
end

tol_S = 1e-10;
tol_G = 1e-20;

% BC: log-transform of boundary conditions
% At the open surface  :  u = ln(Pg - Pv_inf)
u_boundary  = log(max(Pg - Pv_inf, 1e-12));

% =========================================================================
% IDENTIFY GAS PORES FROM VAPOR CLUSTER
% =========================================================================
vaporClusters = network.dynamic.vaporClusters.Clusters;

if isempty(vaporClusters)
    % No vapour region — fill with Psat everywhere and delegate to liquid solver
    Pv = Psat * ones(Np, 1);
    if isempty(network.dynamic.Pv)
        network.dynamic.Pv = Pv;
    else
        network.dynamic.Pv(:, end+1) = Pv;
    end
    network = solveLiquidPressure(network);
    return
end

% Use the largest vapour cluster
[~, idx] = max(cellfun(@(c) numel(c.Pores), vaporClusters));
cluster  = vaporClusters{idx};

GP  = unique(cluster.Pores(:));
NGP = numel(GP);

map     = zeros(Np, 1);
map(GP) = 1:NGP;

% =========================================================================
% PORE COORDINATES — needed to identify the open-surface pores
% =========================================================================
coords = network.static.merged.poreCoordinates;

z_boundary = coords(VAPOR_PORE_MIN:Np, 3);
z_openFace = max(z_boundary);
openFaceTol = (max(z_boundary) - min(z_boundary)) * 1e-6 + 1e-12;

% =========================================================================
% ASSEMBLE  G * U = B
% =========================================================================
I_idx = [];
J_idx = [];
V_val = [];
B     = zeros(NGP, 1);

for ii = 1:NGP

    i        = GP(ii);
    diag_sum = 0;

    neighT = TNP(i, :);
    neighT = neighT(neighT > 0);

    for t = neighT

        p1 = Throats(t, 1);
        p2 = Throats(t, 2);
        j  = p1 + p2 - i;

        % Diffusive conductance g_ij
        gij = (Aij(t) * D_v / Lij(t)) * (Pg * Mv / (R * Tavg));
        if gij <= tol_G, continue; end

        Sj = throatS(t);

        if j < VAPOR_PORE_MIN
            % ----------------------------------------------------------
            % Neighbour j is a porous-block pore.
            % Throat t connects the vapour region to the liquid block.
            %
            % FULLY LIQUID throat (Sj ~ 1): no vapour path → skip.
            % PARTIAL throat (0 < Sj < 1):  meniscus inside throat t.
            %   BC: u = ln(Pg - Pv_star(t))   [Kelvin-corrected, Eq.4.21]
            % DRY throat (Sj ~ 0):  both sides vapour — j should be in
            %   the vapour cluster already; if not, treat as open.
            % ----------------------------------------------------------
            if Sj > tol_S && Sj < 1 - tol_S
                % PARTIAL throat: Kelvin-corrected interface BC
                u_interface = log(max(Pg - Pv_star(t), 1e-12));
                diag_sum    = diag_sum + gij;
                B(ii)       = B(ii)   + gij * u_interface;

            elseif Sj <= tol_S
                % DRY porous throat whose liquid-side pore is not in the
                % vapour cluster (unusual, but handle gracefully).
                % Treat as open boundary.
                diag_sum = diag_sum + gij;
                B(ii)    = B(ii)   + gij * u_boundary;
            end
            % Fully liquid: no contribution (gij * (u_i - u_j) = 0 because
            % the liquid side maintains Pv = Psat everywhere, but the throat
            % is sealed — correct to skip).

        elseif map(j) > 0
            % ----------------------------------------------------------
            % Internal vapour-vapour connection — unknown u_j
            % ----------------------------------------------------------
            jj = map(j);
            I_idx(end+1) = ii; %#ok<AGROW>
            J_idx(end+1) = jj; %#ok<AGROW>
            V_val(end+1) = -gij; %#ok<AGROW>
            diag_sum     = diag_sum + gij;

        else
            % ----------------------------------------------------------
            % j is a boundary-block pore outside the cluster map.
            % Treat as open boundary (should not happen with correct
            % cluster detection, but guard anyway).
            % ----------------------------------------------------------
            diag_sum = diag_sum + gij;
            B(ii)    = B(ii)   + gij * u_boundary;
        end
    end

    % Isolated node — pin to open boundary to avoid singular row
    if diag_sum < tol_G
        diag_sum = 1;
        B(ii)    = u_boundary;
    end

    I_idx(end+1) = ii; %#ok<AGROW>
    J_idx(end+1) = ii; %#ok<AGROW>
    V_val(end+1) = diag_sum; %#ok<AGROW>
end

G_mat = sparse(I_idx, J_idx, V_val, NGP, NGP);

% =========================================================================
% DIRICHLET BC ON OPEN-SURFACE BOUNDARY PORES
% =========================================================================
for ii = 1:NGP
    i = GP(ii);
    if i <= Np_porous, continue; end   % not a boundary-block pore

    if abs(coords(i, 3) - z_openFace) <= openFaceTol
        G_mat(ii, :)  = 0;
        G_mat(ii, ii) = 1;
        B(ii)         = u_boundary;
    end
end

% =========================================================================
% SOLVE  G * U = B
% =========================================================================
[U, flag] = pcg(G_mat, B, 1e-10, 2000);
if flag ~= 0
    warning('solveVaporPressure: PCG did not converge (flag=%d). Using direct solve.', flag);
    U = G_mat \ B;
end

% =========================================================================
% RECOVER Pv FROM LOG-TRANSFORM
% =========================================================================
Pv = zeros(Np, 1);

% Liquid-block pores: saturated vapour pressure
Pv(1:VAPOR_PORE_MIN-1) = Psat;

% Gas pores
for ii = 1:NGP
    i     = GP(ii);
    Pv(i) = Pg - exp(U(ii));
end

% Physical bounds: 0 ≤ Pv ≤ Psat
Pv = max(Pv, 0);
Pv = min(Pv, Psat);

% =========================================================================
% STORE
% =========================================================================
if isempty(network.dynamic.Pv)
    network.dynamic.Pv = Pv;
else
    network.dynamic.Pv(:, end+1) = Pv;
end

% Cascade → liquid pressure
network = solveLiquidPressure(network);

end