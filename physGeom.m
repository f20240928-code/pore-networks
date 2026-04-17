function phys = physGeom()
% -------------------------------------------------------------
% physGeom
%
% Geometry-only parameters required to build static network.
%
% Contains:
%   - Grid spacing
%   - Boundary layer count
%
% No thermodynamics.
% No transport properties.
% No densities.
% No mass.
% -------------------------------------------------------------

    % --- Grid spacing (meters) ---
    phys.dx = 1e-4;
    phys.dy = 1e-4;
    phys.dz = 1e-4;
 
    % --- Number of boundary layers ---
    phys.nb = 3;
    % --- throat sample radius ---
    phys.r_t = 5e-5;   % example throat radius (meters)

end