function network = solveLiquidPressure(network)
% Solves viscous liquid pressure field per cluster.
%
% For each liquid cluster:
%   - Assemble Hagen-Poiseuille conductance matrix over liquid throats
%   - Apply Dirichlet BC at interface throats: Pl = Pv - Pc
%   - Solve sparse linear system
%
% Pc(t) = 2*sigma*cos(theta)/r(t)  [positive, since Pl < Pv at meniscus]

Throats   = network.static.merged.Throats;
Np        = network.static.merged.Np;
throatRad = network.static.merged.throatRadius;
throatLen = network.static.merged.throatLength;

phys   = network.dynamic.physThermo;
mu_l   = phys.mu_l;
sigma  = phys.sigma;
theta  = phys.theta;

VAPOR_PORE_MIN = network.static.merged.vaporPoreStart;

% Current state
if isempty(network.dynamic.Pv)
    Pv = zeros(Np,1);
else
    Pv = network.dynamic.Pv(:,end);
end

if isfield(network.dynamic,'throatsaturations') && ...
        ~isempty(network.dynamic.throatsaturations)
    throatS = network.dynamic.throatsaturations(:,end);
else
    throatS = network.dynamic.liquidvolume(:,end) ./ ...
              network.static.merged.throatVolume;
end

liquidVol = network.dynamic.liquidvolume(:,end);
clusters  = network.dynamic.liquidClusters.Clusters;

tol_S = 1e-10;
Pl_new = zeros(Np,1);

% ==========================================================================
% SOLVE PER CLUSTER
% ==========================================================================
for c = 1:length(clusters)

    pores = clusters{c}.Pores(:);
    n     = length(pores);
    if n == 0, continue; end

    A   = sparse(n, n);
    b   = zeros(n, 1);

    map        = zeros(Np,1);
    map(pores) = 1:n;

    % ------------------------------------------------------------------
    % CONDUCTANCE MATRIX — fully liquid throats within this cluster
    % ------------------------------------------------------------------
    for t = 1:network.static.merged.Nt

        % Only fully liquid throats contribute to viscous flow
        if throatS(t) < 1 - tol_S, continue; end
        if liquidVol(t) <= 0,       continue; end

        i = Throats(t,1);
        j = Throats(t,2);

        if map(i) == 0 || map(j) == 0, continue; end

        r  = throatRad(t);
        L  = throatLen(t);
        G  = (pi * r^4) / (8 * mu_l * L);

        ii = map(i);
        jj = map(j);

        A(ii,ii) = A(ii,ii) + G;
        A(jj,jj) = A(jj,jj) + G;
        A(ii,jj) = A(ii,jj) - G;
        A(jj,ii) = A(jj,ii) - G;
    end

    % ------------------------------------------------------------------
    % INTERFACE BC — at partially-filled throats (0 < S < 1)
    % Pl(liquid_pore) = Pv(gas_side) - Pc(t)
    % where Pc = 2*sigma*cos(theta)/r  [positive]
    % ------------------------------------------------------------------
    refSet = false;

    for t = 1:network.static.merged.Nt

        S = throatS(t);
        if S <= tol_S || S >= 1 - tol_S, continue; end
        if liquidVol(t) <= 0,             continue; end

        i = Throats(t,1);
        j = Throats(t,2);

        % Identify which side is liquid (in this cluster) and which is gas
        liquidPore = 0;
        gasPore    = 0;

        if map(i) ~= 0 && (j >= VAPOR_PORE_MIN || map(j) == 0)
            liquidPore = i;
            gasPore    = j;
        elseif map(j) ~= 0 && (i >= VAPOR_PORE_MIN || map(i) == 0)
            liquidPore = j;
            gasPore    = i;
        elseif map(i) ~= 0 && map(j) == 0
            % j is a liquid-block pore but not in this cluster
            % — could be a dry pore adjacent to interface
            liquidPore = i;
            gasPore    = j;
        elseif map(j) ~= 0 && map(i) == 0
            liquidPore = j;
            gasPore    = i;
        end

        if liquidPore == 0, continue; end

        r  = throatRad(t);
        Pc = (2 * sigma * cos(theta)) / r;   % positive [Pa]

        % BC: Pl(liquidPore) = Pv(gasPore) - Pc
        ll        = map(liquidPore);
        A(ll,:)   = 0;
        A(ll,ll)  = 1;
        b(ll)     = Pv(gasPore) - Pc;
        refSet    = true;
    end

    % ------------------------------------------------------------------
    % FALLBACK — trapped cluster (no interface throats)
    % ------------------------------------------------------------------
    if ~refSet
        A(1,:)  = 0;
        A(1,1)  = 1;
        b(1)    = mean(Pv(pores));
    end

    % ------------------------------------------------------------------
    % SOLVE
    % ------------------------------------------------------------------
    Pl_local = A \ b;

    for k = 1:n
        Pl_new(pores(k)) = Pl_local(k);
    end
end

% ==========================================================================
% STORE
% ==========================================================================
if isempty(network.dynamic.Pl)
    network.dynamic.Pl = Pl_new;
else
    network.dynamic.Pl(:,end+1) = Pl_new;
end

% Store Pc for diagnostics
Pc_new = Pv - Pl_new;
if ~isfield(network.dynamic,'Pc') || isempty(network.dynamic.Pc)
    network.dynamic.Pc = Pc_new;
else
    network.dynamic.Pc(:,end+1) = Pc_new;
end

end