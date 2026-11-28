function generate_ground_grid_stl(params)
% GENERATE_GROUND_GRID_STL Generates dual 8x12 (40x40 mm) ground-grid STLs.
%   Writes Ground_Tiles_Even.stl, Ground_Tiles_Odd.stl, and Ground_Grid_Lines.stl
%   directly below the 2040 rail (Y = params.y_ground_mm) in millimeter units.

if nargin < 1 || isempty(params)
    params = params_FFA();
end

here = fileparts(mfilename('fullpath'));
y_g  = params.y_ground_mm;
d    = params.grid_cell_mm;
nx   = params.grid_nx;
nz   = params.grid_nz;
xL0  = params.rail_x_span_mm(1);
xR0  = params.rail_x_span_mm(2);
z0   = params.grid_z_min_mm;
z1   = params.grid_z_max_mm;

[V_ev, F_ev] = init_mesh();
[V_od, F_od] = init_mesh();
[V_ln, F_ln] = init_mesh();

% Left (-X) and Right (+X) 8x12 checkerboard tiles (40 x 40 mm, Y in [y_g-0.3, y_g])
sides = {-1, 1};
for sIdx = 1:2
    sgn = sides{sIdx};
    for ix = 1:nx
        if sgn < 0
            xa = xL0 - ix * d;
            xb = xL0 - (ix - 1) * d;
        else
            xa = xR0 + (ix - 1) * d;
            xb = xR0 + ix * d;
        end
        for jz = 1:nz
            za = z0 + (jz - 1) * d;
            zb = z0 + jz * d;
            if mod(ix + jz, 2) == 0
                [V_ev, F_ev] = append_box(V_ev, F_ev, xa, xb, y_g - 0.30, y_g, za, zb);
            else
                [V_od, F_od] = append_box(V_od, F_od, xa, xb, y_g - 0.30, y_g, za, zb);
            end
        end
    end
end

% Crisp dark 0.8 mm wide grid lines (Y in [y_g, y_g+0.08] mm)
hw = 0.40;
for sIdx = 1:2
    sgn = sides{sIdx};
    if sgn < 0
        xA = xL0 - nx * d;
        xB = xL0;
    else
        xA = xR0;
        xB = xR0 + nx * d;
    end
    for ix = 0:nx
        xc = xA + ix * d;
        [V_ln, F_ln] = append_box(V_ln, F_ln, xc - hw, xc + hw, y_g, y_g + 0.08, z0 - hw, z1 + hw);
    end
    for jz = 0:nz
        zc = z0 + jz * d;
        [V_ln, F_ln] = append_box(V_ln, F_ln, xA - hw, xB + hw, y_g, y_g + 0.08, zc - hw, zc + hw);
    end
end

stlwrite(triangulation(F_ev, V_ev), fullfile(here, 'Ground_Tiles_Even.stl'));
stlwrite(triangulation(F_od, V_od), fullfile(here, 'Ground_Tiles_Odd.stl'));
stlwrite(triangulation(F_ln, V_ln), fullfile(here, 'Ground_Grid_Lines.stl'));
end

function [V, F] = init_mesh()
V = zeros(0, 3);
F = zeros(0, 3);
end

function [V, F] = append_box(V, F, x0, x1, y0, y1, z0, z1)
n0 = size(V, 1);
vb = [ ...
    x0, y0, z0; ... % 1
    x1, y0, z0; ... % 2
    x1, y1, z0; ... % 3
    x0, y1, z0; ... % 4
    x0, y0, z1; ... % 5
    x1, y0, z1; ... % 6
    x1, y1, z1; ... % 7
    x0, y1, z1];    % 8
fb = [ ...
    1, 3, 2; 1, 4, 3; ... % -Z
    5, 6, 7; 5, 7, 8; ... % +Z
    1, 5, 8; 1, 8, 4; ... % -X
    2, 3, 7; 2, 7, 6; ... % +X
    1, 2, 6; 1, 6, 5; ... % -Y
    4, 8, 7; 4, 7, 3];    % +Y
V = [V; vb];
F = [F; fb + n0];
end
