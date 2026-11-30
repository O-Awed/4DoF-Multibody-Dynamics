function [waypoints_xyz, pick_center_mm, place_center_mm, seg_durations, pick_drop_s, T_total] = grid_to_waypoints_FFA(pick_grid, place_grid, params, t_start_hold)
% GRID_TO_WAYPOINTS_FFA Converts dual 8x12 [side, row, col] grid cells into
%   a full 8x4 Cartesian waypoint table [X_mm, Y_mm, Z_mm, z_rail_mm]
%   (Home -> Above Pick -> Pick -> Lift -> Above Place -> Place/Drop -> Retract -> Home),
%   and optionally computes distance- & actuator-speed-scaled segment durations
%   along with synchronized [t_pick, t_release] and total cycle time T_total.
%   - side: -1 for Left (-X) 8x12 grid, +1 for Right (+X) 8x12 grid.
%   - row : 1..8 outward perpendicular to the 2040 rail (40 mm per cell).
%   - col : 1..12 along the +Z 2040 rail (40 mm per cell).
%   Places the 2-part workpiece directly on the ground (Y = params.y_ground_mm)
%   at pick_grid and drops onto ground at place_grid from +10 mm height.

if nargin < 3 || isempty(params)
    params = params_FFA();
end
if nargin < 4 || isempty(t_start_hold)
    t_start_hold = params.t_start_hold;
end

[ts_pick_ground, pick_center_mm]  = grid_cell_to_ts(pick_grid,  0.0,   params);
[ts_pick_high,   ~]               = grid_cell_to_ts(pick_grid,  150.0, params);
[ts_place_drop,  place_center_mm] = grid_cell_to_ts(place_grid, 10.0,  params);
[ts_place_high,  ~]               = grid_cell_to_ts(place_grid, 150.0, params);

wp_home = [params.X_home, params.Y_home, params.Z_home, params.z_rail_home];

waypoints_xyz = [ ...
    wp_home; ...
    ts_pick_high; ...
    ts_pick_ground; ...
    ts_pick_high; ...
    ts_place_high; ...
    ts_place_drop; ...
    ts_place_high; ...
    wp_home];

if nargout >= 4
    [seg_durations, pick_drop_s, T_total] = compute_segment_durations_FFA(waypoints_xyz, t_start_hold, params);
end
end

function [ts_wp, cell_center_mm] = grid_cell_to_ts(grid_coord, dy_mm, params)
side = double(grid_coord(1));
row  = min(max(double(grid_coord(2)), 1.0), params.grid_nx);
col  = min(max(double(grid_coord(3)), 1.0), params.grid_nz);
d    = params.grid_cell_mm;

if side < 0.0
    px = params.rail_x_span_mm(1) - (row - 0.5) * d;
else
    px = params.rail_x_span_mm(2) + (row - 0.5) * d;
end
pz = params.grid_z_min_mm + (col - 0.5) * d;
py = params.y_ground_mm;
cell_center_mm = [px, py, pz];

% Choose optimal rail position z_rail to keep planar reach near r_pf_opt_mm
dx    = px - params.x_turret;
d_pf  = params.d_lat + params.pf_rel_ts_mm(1);
r_opt = params.r_pf_opt_mm;
dz_des = sqrt(max(10.0 * 10.0, r_opt * r_opt + d_pf * d_pf - dx * dx));
z_rail = min(params.z_rail_max, max(params.z_rail_min, pz - params.z_turret0 - dz_des));

% Closed-form turret yaw and Transform Sensor pose matching piece center + dy_mm
dz    = pz - params.z_turret0 - z_rail;
r_pf  = sqrt(max(1.0, dx * dx + dz * dz - d_pf * d_pf));
th0   = atan2d(-r_pf * dx + d_pf * dz, d_pf * dx + r_pf * dz);
r_fwd = r_pf - params.pf_rel_ts_mm(3);

X_ts = params.x_turret  + params.d_lat * cosd(th0) - r_fwd * sind(th0);
Y_ts = (py + dy_mm) - params.pf_rel_ts_mm(2);
Z_ts = params.z_turret0 + z_rail + params.d_lat * sind(th0) + r_fwd * cosd(th0);

ts_wp = [X_ts, Y_ts, Z_ts, z_rail];
end
