function makeDryingVideo_Journal3D(network, durationSec)

if nargin < 2
    durationSec = 20;
end

coords        = network.static.merged.poreCoordinates;
Throats       = network.static.merged.Throats;
throatRad     = network.static.merged.throatRadius;

poreSatHist   = network.dynamic.poresaturations;
throatSatHist = network.dynamic.throatsaturations;
orientHist    = network.dynamic.liquidOrientation;

timeArray = network.dynamic.timeLog.time;

Nt = size(Throats,1);
nSteps = size(poreSatHist,2);

fps = 25;
totalFrames = durationSec * fps;
frameIdx = round(linspace(1,nSteps,totalFrames));

%% ===== FIGURE =====
fig = figure('Color','w','Renderer','opengl');
axis equal
hold on
view(35,25)
lighting gouraud
camlight headlight

xlim([min(coords(:,1)) max(coords(:,1))])
ylim([min(coords(:,2)) max(coords(:,2))])
zlim([min(coords(:,3)) max(coords(:,3))])

%% ===== PRECREATE =====
nCirc = 16;

liquidSurf = gobjects(Nt,1);
vaporSurf  = gobjects(Nt,1);
meniscus   = gobjects(Nt,1);

baseZ = cell(Nt,1);
rigidT = cell(Nt,1);

for t = 1:Nt

    i = Throats(t,1);
    j = Throats(t,2);

    P1 = coords(i,:);
    P2 = coords(j,:);
    Lvec = P2 - P1;
    L = norm(Lvec);
    if L == 0
        continue
    end

    dir = Lvec / L;

    % --- Build cylinder along Z axis ---
    [X,Y,Z] = cylinder(throatRad(t),nCirc);
    Z = Z * L;
    baseZ{t} = Z;

    % --- Compute rigid transform ---
    zAxis = [0 0 1];

    if norm(cross(zAxis,dir)) < 1e-12
        if dot(zAxis,dir) > 0
            R = eye(4);
        else
            R = makehgtform('axisrotate',[1 0 0],pi);
        end
    else
        rotAxis = cross(zAxis,dir);
        rotAxis = rotAxis / norm(rotAxis);
        rotAngle = acos(dot(zAxis,dir));
        R = makehgtform('axisrotate',rotAxis,rotAngle);
    end

    T = makehgtform('translate',P1);
    rigidT{t} = T * R;

    % --- Vapor shell ---
    vaporSurf(t) = surf(X,Y,Z, ...
        'FaceColor',[0.7 0.7 0.7], ...
        'EdgeColor','none', ...
        'FaceAlpha',0.12);

    set(vaporSurf(t),'Matrix',rigidT{t});

    % --- Liquid core ---
    liquidSurf(t) = surf(X*0.85,Y*0.85,Z, ...
        'FaceColor',[0 0.3 1], ...
        'EdgeColor','none', ...
        'FaceAlpha',0.95);

    set(liquidSurf(t),'Matrix',rigidT{t});

    % --- Meniscus ---
    [xs,ys,zs] = sphere(10);
    meniscus(t) = surf(xs*throatRad(t)*0.85, ...
                       ys*throatRad(t)*0.85, ...
                       zs*throatRad(t)*0.85, ...
                       'FaceColor',[0 0.4 1], ...
                       'EdgeColor','none');

end

porePlot = scatter3(coords(:,1),coords(:,2),coords(:,3), ...
                    120,poreSatHist(:,1),'filled');

colormap(jet)
caxis([0 1])
colorbar

%% ===== VIDEO =====
v = VideoWriter('Drying_Journal3D.mp4','MPEG-4');
v.FrameRate = fps;
v.Quality = 100;
open(v);

%% ===== LOOP =====
for idx = 1:length(frameIdx)

    k = frameIdx(idx);

    poreSat   = poreSatHist(:,k);
    throatSat = throatSatHist(:,k);
    orient    = orientHist(:,:,k);

    set(porePlot,'CData',poreSat);

    for t = 1:Nt

        S = throatSat(t);

        if S <= 0
            set(liquidSurf(t),'Visible','off');
            continue
        end

        set(liquidSurf(t),'Visible','on');

        Znew = baseZ{t} * S;
        set(liquidSurf(t),'ZData',Znew);

    end

    title(sprintf('Time = %.3f s', ...
        timeArray(min(k,length(timeArray)))));

    drawnow
    frame = getframe(fig);
    writeVideo(v,frame);
end

close(v);
close(fig);

disp('Journal-grade video created.')

end