function [px_mm, py_mm, pz_mm] = workpiece_3d_pose_FFA(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, pick_drop_s, params)
% WORKPIECE_3D_POSE_FFA Stateless 3D Pick-Carry-Drop pose [px, py, pz] (mm).
%   1) t < t_pick:   Resting on the ground below 2040 rail at Left grid Pick cell.
%   2) t_pick..t_drop: Carried locked to the electromagnet end-effector face.
%   3) t > t_drop:   Released above Right grid Place cell and falls under gravity onto the ground.

t_pick    = pick_drop_s(1);
t_release = pick_drop_s(2);

% Pick pose on ground at t = t_pick
[Xp, Yp, Zp, ~, qp_cmd] = plan_trajectory_FFA(t_pick, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params);
[x_pick_pf, y_pick_pf, z_pick_pf] = ee_to_piece(Xp, Yp, Zp, qp_cmd(2), params);

% Drop floor (exact ground surface right below the 2040 rail)
[Xr, Yr, Zr, ~, qr_cmd] = plan_trajectory_FFA(t_release, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params);
[x_rel_pf, y_rel_pf, z_rel_pf] = ee_to_piece(Xr, Yr, Zr, qr_cmd(2), params);
y_drop_floor = params.y_ground_mm;

if t < t_pick
    px_mm = x_pick_pf;
    py_mm = y_pick_pf;
    pz_mm = z_pick_pf;
elseif t <= t_release
    [X, Y, Z, ~, q_cmd] = plan_trajectory_FFA(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params);
    [px_mm, py_mm, pz_mm] = ee_to_piece(X, Y, Z, q_cmd(2), params);
else
    dt_fall = max(0.0, t - t_release);
    px_mm = x_rel_pf;
    pz_mm = z_rel_pf;
    py_mm = max(y_drop_floor, y_rel_pf - 0.5 * params.g * dt_fall * dt_fall);
end
end

function [px, py, pz] = ee_to_piece(X_mm, Y_mm, Z_mm, q0_deg, params)
px = X_mm + params.pf_rel_ts_mm(1)*cosd(q0_deg) - params.pf_rel_ts_mm(3)*sind(q0_deg);
py = Y_mm + params.pf_rel_ts_mm(2);
pz = Z_mm + params.pf_rel_ts_mm(1)*sind(q0_deg) + params.pf_rel_ts_mm(3)*cosd(q0_deg);
end
