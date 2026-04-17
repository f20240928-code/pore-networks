function network = updatePoreVolume(network)
% updatePoreVolume
%
% TWO responsibilities:
%
%   1. EXPLICIT VAPORISATION — consumes network.dynamic.poreVaporisationQueue
%      set by updateVolume. Removes the requested liquid volume from the
%      specified pores. Used when timeStepper targets a pore directly.
%
%   2. GEOMETRIC SYNC — for all pores not in the queue, derives liquid/vapor
%      split from connected throat orientations. Since pores are volumeless
%      in the current model, pore liquid volume = poreVol if any connected
%      throat has liquid oriented toward that pore, else 0.
%
% Called by updateVolume, before updateThroatSaturation fires.
% Overwrites current end-column of poreLiquidVolume / poreVaporVolume.

Throats  = network.static.merged.Throats;
TNP      = network.static.merged.TNP;
poreVol  = network.static.merged.poreVolume;
Np       = network.static.merged.Np;

% ==========================================================================
% SAFE ORIENTATION READ
% liquidOrientation does not exist on the very first cascade call fired
% during initialiseDynamic, before computeLiquidOrientation has ever run.
% In that case all pores are liquid (fully saturated), so set them all
% to full and return — no orientation-based sync needed yet.
% ==========================================================================
if ~isfield(network.dynamic, 'liquidOrientation') || ...
        isempty(network.dynamic.liquidOrientation)

    if isempty(network.dynamic.poreLiquidVolume) || ...
            isvector(network.dynamic.poreLiquidVolume)
        network.dynamic.poreLiquidVolume = poreVol;
        network.dynamic.poreVaporVolume  = zeros(Np, 1);
    else
        network.dynamic.poreLiquidVolume(:, end) = poreVol;
        network.dynamic.poreVaporVolume(:,  end) = zeros(Np, 1);
    end

    network.dynamic.poreVaporisationQueue.poreIDs = [];
    network.dynamic.poreVaporisationQueue.dV      = [];
    return
end

% Safe read — handles both 2D (first computeLiquidOrientation call)
% and 3D (all subsequent calls)
ori_raw = network.dynamic.liquidOrientation;
if ndims(ori_raw) == 3
    ori = ori_raw(:, :, end);
else
    ori = ori_raw;
end

% ==========================================================================
% CONSUME VAPORISATION QUEUE
% ==========================================================================
if isfield(network.dynamic, 'poreVaporisationQueue') && ...
        ~isempty(network.dynamic.poreVaporisationQueue.poreIDs)
    qPores = network.dynamic.poreVaporisationQueue.poreIDs;
    qdV    = network.dynamic.poreVaporisationQueue.dV;
else
    qPores = [];
    qdV    = [];
end

% Current pore volumes
if isempty(network.dynamic.poreLiquidVolume)
    poreLiquid = poreVol;
    poreVapor  = zeros(Np, 1);
elseif isvector(network.dynamic.poreLiquidVolume)
    poreLiquid = network.dynamic.poreLiquidVolume;
    poreVapor  = network.dynamic.poreVaporVolume;
else
    poreLiquid = network.dynamic.poreLiquidVolume(:, end);
    poreVapor  = network.dynamic.poreVaporVolume(:,  end);
end

% Apply explicit vaporisation from queue
for k = 1:length(qPores)
    p  = qPores(k);
    dV = min(qdV(k), poreLiquid(p));
    poreLiquid(p) = poreLiquid(p) - dV;
    poreVapor(p)  = poreVol(p) - poreLiquid(p);
end

% ==========================================================================
% GEOMETRIC SYNC
% For all pores not in the queue, derive liquid/vapor state from connected
% throat orientations. A pore is liquid if any connected throat has liquid
% oriented toward it (ori == 1 on the side facing that pore).
% ==========================================================================
qSet = false(Np, 1);
if ~isempty(qPores)
    qSet(qPores) = true;
end

for p = 1:Np
    if qSet(p), continue; end

    connT = TNP(p, TNP(p,:) > 0);

    if isempty(connT)
        poreLiquid(p) = 0;
        poreVapor(p)  = poreVol(p);
        continue
    end

    isLiquidPore = false;
    for t = connT
        side = 1 + (Throats(t, 2) == p);   % 1 if p==pore_i, 2 if p==pore_j
        if ori(t, side) == 1
            isLiquidPore = true;
            break
        end
    end

    if isLiquidPore
        poreLiquid(p) = poreVol(p);
        poreVapor(p)  = 0;
    else
        poreLiquid(p) = 0;
        poreVapor(p)  = poreVol(p);
    end
end

% ==========================================================================
% STORE — overwrite current end-column
% ==========================================================================
if isempty(network.dynamic.poreLiquidVolume) || ...
        isvector(network.dynamic.poreLiquidVolume)
    network.dynamic.poreLiquidVolume = poreLiquid;
    network.dynamic.poreVaporVolume  = poreVapor;
else
    network.dynamic.poreLiquidVolume(:, end) = poreLiquid;
    network.dynamic.poreVaporVolume(:,  end) = poreVapor;
end

% Clear queue
network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];

end