function diagnosticClusterCheck(network)
% diagnosticClusterCheck
%
% Runs after timeStepper to identify the cause of trapped clusters.
% Three checks:
%   1. Cluster boundary status — size, throat count, boundary throats
%   2. Trapped cluster liquid inventory
%   3. Orientation/volume inconsistency — throats with liquid but ori=[0,0]

fprintf('\n================ CLUSTER DIAGNOSTIC ================\n')

% ==========================================================================
% REFRESH CLUSTER STATE
% ==========================================================================
network = phaseClusterFinder(network);

numClusters     = network.dynamic.liquidClusters.numberOfClusters;
isolatedThroats = network.dynamic.liquidClusters.isolatedThroats;
Clusters        = network.dynamic.liquidClusters.Clusters;

fprintf('Clusters     : %d\n', numClusters)
fprintf('Isolated     : %d\n', length(isolatedThroats))
fprintf('Total liquid : %.4e m³\n\n', ...
    sum(network.dynamic.liquidvolume(:, end)))

% ==========================================================================
% CHECK 1: PER-CLUSTER SUMMARY
% ==========================================================================
fprintf('--- Check 1: cluster inventory ---\n')
fprintf('%-6s %-8s %-10s %-14s %-10s\n', ...
    'CID', 'Pores', 'Throats', 'BoundaryT', 'Status')

for c = 1:numClusters
    cl     = Clusters{c};
    nB     = length(cl.BoundaryThroats);
    status = 'OK';
    if nB == 0
        status = 'TRAPPED';
    end
    fprintf('%-6d %-8d %-10d %-14d %-10s\n', ...
        c, length(cl.Pores), length(cl.Throats), nB, status)
end

% ==========================================================================
% CHECK 2: TRAPPED CLUSTER LIQUID INVENTORY
% ==========================================================================
fprintf('\n--- Check 2: trapped cluster liquid ---\n')

anyTrapped = false;
lv = network.dynamic.liquidvolume(:, end);

for c = 1:numClusters
    cl = Clusters{c};
    if ~isempty(cl.BoundaryThroats), continue; end

    anyTrapped   = true;
    totalLiq     = sum(lv(cl.Throats));
    maxLiq       = max(lv(cl.Throats));

    fprintf('Cluster %d TRAPPED\n', c)
    fprintf('  Total liquid  : %.4e m³\n', totalLiq)
    fprintf('  Max in throat : %.4e m³\n', maxLiq)
    fprintf('  Throat IDs    : %s\n', num2str(cl.Throats(:)'))
    fprintf('  Throat vols   : %s\n', num2str(lv(cl.Throats(:))'))
end

if ~anyTrapped
    fprintf('  No trapped clusters found.\n')
end

% ==========================================================================
% CHECK 3: ORIENTATION / VOLUME INCONSISTENCY
% Throats with liquidvolume > 0 but ori = [0 0] (classified as dry
% despite having liquid — breaks boundary detection chain).
% ==========================================================================
fprintf('\n--- Check 3: orientation/volume inconsistency ---\n')

throatVol = network.static.merged.throatVolume;
ori       = network.dynamic.liquidOrientation(:, :, end);

% Threshold consistent with timeStepper Step 6 floor
zeroThr   = throatVol * 1e-10;
suspicious = find(lv > zeroThr & ori(:,1) == 0 & ori(:,2) == 0);

fprintf('Throats with liquid > threshold but ori=[0,0]: %d\n', ...
    length(suspicious))

if ~isempty(suspicious)
    fprintf('%-8s %-14s %-14s %-10s\n', ...
        'ThroatID', 'liquidVol', 'throatVol', 'S')
    for k = 1:length(suspicious)
        t  = suspicious(k);
        St = lv(t) / throatVol(t);
        fprintf('%-8d %-14.4e %-14.4e %-10.6f\n', t, lv(t), throatVol(t), St)
    end
    fprintf('\n  FIX NEEDED: computeLiquidOrientation zero threshold\n')
    fprintf('  Change:  elseif St <= 0\n')
    fprintf('  To:      elseif liquidVol(t) <= throatVol(t) * 1e-10\n')
else
    fprintf('  No inconsistencies found.\n')
end

% ==========================================================================
% CHECK 4: ISOLATED THROAT INVENTORY
% ==========================================================================
fprintf('\n--- Check 4: isolated throats ---\n')

if isempty(isolatedThroats)
    fprintf('  No isolated throats.\n')
else
    fprintf('%-8s %-14s %-6s\n', 'ThroatID', 'liquidVol', 'S')
    for k = 1:length(isolatedThroats)
        t  = isolatedThroats(k);
        St = lv(t) / throatVol(t);
        fprintf('%-8d %-14.4e %-6.4f\n', t, lv(t), St)
    end
end

fprintf('\n================ DIAGNOSTIC COMPLETE ================\n\n')

end