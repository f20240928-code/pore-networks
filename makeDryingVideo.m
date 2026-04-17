function makeDryingVideo_Physical3D(network, durationSec)

if nargin < 2
    durationSec = 40;
end

coords      = network.static.merged.poreCoordinates;
Throats     = network.static.merged.Throats;
throatVol   = network.static.merged.throatVolume;
throatRad   = network.static.merged.throatRadius;

poreSatHist    = network.dynamic.poresaturations;
throatSatHist  = network.dynamic.throatsaturations;
orientationHist = network.dynamic.liquidOrientation;

timeArray = network.dynamic.timeLog.time;

Nt = size(Throats,1);
nSteps = size(poreSatHist,2);

fps = 30;
totalFrames = durationSec * fps;
frameIdx = round(linspace(1,nSteps,totalFrames));

v = VideoWriter('Drying_Physical3D.mp4','MPEG-4');
v.FrameRate = fps;
open(v);

fig = figure('Color','w');
set(fig,'Renderer','opengl')

for k = frameIdx

    clf
    hold on

    poreSat   = poreSatHist(:,k);
    throatSat = throatSatHist(:,k);
    orient    = orientationHist(:,:,k);

    % -----------------------------
    % Draw throats with physical liquid length
    % -----------------------------
    for t = 1:Nt

        i = Throats(t,1);
        j = Throats(t,2);

        S = throatSat(t);

        P1 = coords(i,:);
        P2 = coords(j,:);

        Lvec = P2 - P1;
        L    = norm(Lvec);

        if L == 0
            continue
        end

        dir = Lvec / L;

        % Total geometric length
        L_total = L;

        % Liquid length
        L_liq = S * L_total;

        % Determine liquid starting pore using orientation
        startPore = orient(t,1);
        if startPore == i
            P_liq_start = P1;
        else
            P_liq_start = P2;
            dir = -dir;
        end

        P_liq_end = P_liq_start + dir * L_liq;

        % --- Draw vapor part (grey)
        if S < 1
            plot3([P_liq_end(1) P_liq_start(1)+dir(1)*L_total], ...
                  [P_liq_end(2) P_liq_start(2)+dir(2)*L_total], ...
                  [P_liq_end(3) P_liq_start(3)+dir(3)*L_total], ...
                  'Color',[0.7 0.7 0.7], ...
                  'LineWidth', 1 + 4*throatRad(t)/max(throatRad));
        end

        % --- Draw liquid part (blue)
        if S > 0
            plot3([P_liq_start(1) P_liq_end(1)], ...
                  [P_liq_start(2) P_liq_end(2)], ...
                  [P_liq_start(3) P_liq_end(3)], ...
                  'Color',[0 0 1], ...
                  'LineWidth', 1 + 4*throatRad(t)/max(throatRad));
        end

    end

    % -----------------------------
    % Draw pores
    % -----------------------------
    scatter3(coords(:,1),coords(:,2),coords(:,3), ...
        80, poreSat, 'filled')

    axis equal
    view(35,25)
    grid on

    xlim([min(coords(:,1)) max(coords(:,1))])
    ylim([min(coords(:,2)) max(coords(:,2))])
    zlim([min(coords(:,3)) max(coords(:,3))])

    title(sprintf('Time = %.3e s', timeArray(min(k,length(timeArray)))))

    colormap(jet)
    caxis([0 1])
    colorbar

    drawnow
    frame = getframe(fig);
    writeVideo(v,frame);

end

close(v);
close(fig);

disp('Video created: Drying_Physical3D.mp4')

end