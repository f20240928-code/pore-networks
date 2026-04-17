function makeBranchingVideo(network)

coords  = network.static.merged.poreCoordinates;
throats = network.static.merged.Throats;

history = network.dynamic.criticalHistory;

T = length(history);

fig = figure('Color','w');
ax = axes(fig);
view(3); grid on; hold on;
axis equal

xlabel('X'); ylabel('Y'); zlabel('Z');

% -----------------------------------------
% 🔒 FIX AXES (NO RESCALING / NO JITTER)
% -----------------------------------------
xmin = min(coords(:,1)); xmax = max(coords(:,1));
ymin = min(coords(:,2)); ymax = max(coords(:,2));
zmin = min(coords(:,3)); zmax = max(coords(:,3));

pad = 0.05;

dx = xmax - xmin;
dy = ymax - ymin;
dz = zmax - zmin;

if dx == 0, dx = 1; end
if dy == 0, dy = 1; end
if dz == 0, dz = 1; end

xlim([xmin - pad*dx, xmax + pad*dx]);
ylim([ymin - pad*dy, ymax + pad*dy]);
zlim([zmin - pad*dz, zmax + pad*dz]);

axis manual   % 🔥 prevents auto-rescaling

% Optional: fix camera for consistent view
camproj('perspective');
camtarget(mean(coords,1));

% -----------------------------------------
% Video writer
% -----------------------------------------
v = VideoWriter('branching_drying.mp4','MPEG-4');
v.FrameRate = 12;
open(v);

% -----------------------------------------
% MAIN LOOP
% -----------------------------------------
for t = 1:T


cla(ax); hold(ax,'on');

% ================================
% 1. DRAW HISTORY (TREE)
% ================================
for k = 1:t

    tid = history(k);

    % Safety check
    if tid <= 0 || tid > size(throats,1)
        continue;
    end

    p1 = throats(tid,1);
    p2 = throats(tid,2);

    P1 = coords(p1,:);
    P2 = coords(p2,:);

    age = (t - k) / t;

    % 🎨 Color evolution (smoother)
    col = [1-age, 0.3*age, age];

    % Thickness evolution
    lw = 1 + 3*(1 - age);

    line([P1(1) P2(1)],...
         [P1(2) P2(2)],...
         [P1(3) P2(3)],...
         'Color',col,'LineWidth',lw);
end

% ================================
% 2. CURRENT STEP (FRONT)
% ================================
tid = history(t);

if tid > 0 && tid <= size(throats,1)

    p1 = throats(tid,1);
    p2 = throats(tid,2);

    P1 = coords(p1,:);
    P2 = coords(p2,:);

    % 🔥 Highlight active throat
    line([P1(1) P2(1)],...
         [P1(2) P2(2)],...
         [P1(3) P2(3)],...
         'Color',[1 1 0],...
         'LineWidth',5);

    % ================================
    % 3. NODE ACTIVATION (both ends)
    % ================================
    scatter3([P1(1) P2(1)],...
             [P1(2) P2(2)],...
             [P1(3) P2(3)],...
             60,'filled','MarkerFaceColor',[0 1 0]);
end

% ================================
% 4. TITLE
% ================================
title({...
    'Drying Branch Evolution',...
    ['Step ', num2str(t), ' / ', num2str(T)]},...
    'FontSize',14);

drawnow;

frame = getframe(fig);
writeVideo(v,frame);


end

close(v);

disp('🎬 Branching drying video saved');

end
