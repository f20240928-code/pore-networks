function network = updateVolume(network, throatIDs, dV_throat, poreIDs, dV_pore)

Nt = size(network.static.merged.throatVolume, 1);
Np = network.static.merged.Np;

if nargin < 4
poreIDs = [];
dV_pore = [];
end

% --- Validation ---
if length(throatIDs) ~= length(dV_throat)
error('updateVolume: throatIDs and dV_throat must have same length.');
end
if length(poreIDs) ~= length(dV_pore)
error('updateVolume: poreIDs and dV_pore must have same length.');
end
if ~isempty(throatIDs) && (any(throatIDs < 1) || any(throatIDs > Nt))
error('updateVolume: invalid throat ID.');
end
if ~isempty(poreIDs) && (any(poreIDs < 1) || any(poreIDs > Np))
error('updateVolume: invalid pore ID.');
end
if any(dV_throat < 0) || any(dV_pore < 0)
error('updateVolume: removal volumes cannot be negative.');
end

% ==========================================================
% 🔥 STEP 1: CREATE NEW TIME COLUMN (CRITICAL FIX)
% ==========================================================
network.dynamic.liquidvolume(:, end+1) = network.dynamic.liquidvolume(:, end);
network.dynamic.vaporvolume(:,  end+1) = network.dynamic.vaporvolume(:,  end);

% Work on NEW column
liquidVol = network.dynamic.liquidvolume(:, end);
vaporVol  = network.dynamic.vaporvolume(:, end);
throatVol = network.static.merged.throatVolume;

% ==========================================================
% 🔥 STEP 2: APPLY UPDATES
% ==========================================================
for k = 1:length(throatIDs)


tid = throatIDs(k);
dV  = dV_throat(k);

% Safety
if abs((liquidVol(tid) + vaporVol(tid)) - throatVol(tid)) > 1e-8
    error('updateVolume: volume inconsistency in throat %d.', tid);
end

% Clamp removal
dV = min(dV, liquidVol(tid));

liquidVol(tid) = liquidVol(tid) - dV;
vaporVol(tid)  = throatVol(tid) - liquidVol(tid);


end

% Write back
network.dynamic.liquidvolume(:, end) = liquidVol;
network.dynamic.vaporvolume(:,  end) = vaporVol;

% ==========================================================
% 🔥 STEP 3: PORE QUEUE (UNCHANGED)
% ==========================================================
if ~isempty(poreIDs)
network.dynamic.poreVaporisationQueue.poreIDs = poreIDs;
network.dynamic.poreVaporisationQueue.dV      = dV_pore;
else
network.dynamic.poreVaporisationQueue.poreIDs = [];
network.dynamic.poreVaporisationQueue.dV      = [];
end

% ==========================================================
% 🔥 STEP 4: CASCADE (NOW CONSISTENT)
% ==========================================================
network = updateThroatSaturation(network);

end
