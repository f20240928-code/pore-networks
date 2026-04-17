function network = phaseClusterFinder(network)

Throats = network.static.merged.Throats;
Np      = network.static.merged.Np;
TNP     = network.static.merged.TNP;
Nt      = size(Throats,1);

throatSat = network.dynamic.throatsaturations(:,end);
poreSat   = network.dynamic.poresaturations(:,end);

tol = 1e-12;

% ==========================================
% PHASE DEFINITIONS
% ==========================================
porePhase   = poreSat > 1 - tol;   % 1 = liquid
throatPhase = throatSat > 1 - tol; % 1 = liquid

% ==========================================
% -------- LIQUID CLUSTERS (UNCHANGED CORE)
% ==========================================
ClusterID_pore   = zeros(Np,1);
ClusterID_throat = zeros(Nt,1);
Clusters         = {};
queue            = zeros(Np,1);
numClusters      = 0;

for startPore = 1:Np

    if porePhase(startPore) ~= 1 || ClusterID_pore(startPore) ~= 0
        continue
    end

    numClusters = numClusters + 1;
    cid = numClusters;

    head = 1; tail = 1;
    queue(1) = startPore;
    ClusterID_pore(startPore) = cid;

    tempPores   = [];
    tempThroats = [];

    while head <= tail

        P = queue(head); head = head + 1;
        tempPores(end+1) = P;

        connectedThroats = TNP(P, TNP(P,:) > 0);

        for tid = connectedThroats

            if throatPhase(tid) ~= 1
                continue
            end

            if Throats(tid,1) == P
                nbr = Throats(tid,2);
            else
                nbr = Throats(tid,1);
            end

            if porePhase(nbr) == 1

                tempThroats(end+1) = tid;

                if ClusterID_pore(nbr) == 0
                    tail = tail + 1;
                    queue(tail) = nbr;
                    ClusterID_pore(nbr) = cid;
                end
            end
        end
    end

    clusterPores   = unique(tempPores);
    clusterThroats = unique(tempThroats);

    % -------- FIXED boundary detection --------
    tempBoundary = [];

    for p = clusterPores

        connectedThroats = TNP(p, TNP(p,:) > 0);

        for t = connectedThroats
            i = Throats(t,1);
            j = Throats(t,2);

            if ~(ClusterID_pore(i)==cid && ClusterID_pore(j)==cid)
                if throatSat(t) > 0
                    tempBoundary(end+1) = t;
                end
            end
        end
    end

    tempBoundary = unique(tempBoundary);

    ClusterID_throat(clusterThroats) = cid;

    Clusters{cid}.ID              = cid;
    Clusters{cid}.Pores           = clusterPores;
    Clusters{cid}.Throats         = clusterThroats;
    Clusters{cid}.BoundaryThroats = tempBoundary;
    Clusters{cid}.NumPores        = length(clusterPores);
    Clusters{cid}.NumThroats      = length(clusterThroats);
    Clusters{cid}.IsTrapped       = isempty(tempBoundary);
end

% ==========================================
% -------- VAPOR CLUSTERS (NEW)
% ==========================================
vaporClusterID = zeros(Np,1);
vaporClusters  = {};
visited        = false(Np,1);
cid = 0;

for start = 1:Np

    if visited(start) || porePhase(start)==1
        continue
    end

    cid = cid + 1;
    queue = start;
    temp = [];

    while ~isempty(queue)

        p = queue(1); queue(1)=[];

        if visited(p)
            continue
        end

        visited(p)=true;
        vaporClusterID(p)=cid;
        temp(end+1)=p;

        connectedThroats = TNP(p, TNP(p,:)>0);

        for t = connectedThroats

            if throatPhase(t)==1
                continue
            end

            if Throats(t,1)==p
                nbr = Throats(t,2);
            else
                nbr = Throats(t,1);
            end

            if ~visited(nbr) && porePhase(nbr)==0
                queue(end+1)=nbr;
            end
        end
    end

    vaporClusters{cid}.Pores = temp;
end

% ==========================================
% -------- BOUNDARY CONNECTION (CRITICAL)
% ==========================================
Np_porous = network.static.porous.Np;

vaporConnected = false(length(vaporClusters),1);

for i = 1:Np
    if i > Np_porous
        cid = vaporClusterID(i);
        if cid > 0
            vaporConnected(cid) = true;
        end
    end
end

% ==========================================
% STORE (COMPATIBLE + EXTENDED)
% ==========================================
network.dynamic.liquidClusters.numberOfClusters  = numClusters;
network.dynamic.liquidClusters.clusterID_throat  = ClusterID_throat;
network.dynamic.liquidClusters.clusterID_pore    = ClusterID_pore;
network.dynamic.liquidClusters.Clusters          = Clusters;

network.dynamic.phase.porePhase   = porePhase;
network.dynamic.phase.throatPhase = throatPhase;

network.dynamic.phase.vaporClusterID = vaporClusterID;
network.dynamic.phase.vaporClusters  = vaporClusters;
network.dynamic.phase.vaporConnected = vaporConnected;

end