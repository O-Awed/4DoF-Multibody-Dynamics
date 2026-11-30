function [px_mm, py_mm, pz_mm] = workpiece_3d_pose_FFA(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, pick_drop_s, params, use_rail_pid, z_rail_meas_mm)
% WORKPIECE_3D_POSE_FFA Stateless 3D Pick-Carry-Drop pose [px, py, pz] (mm).
%   1) t < t_pick:   Resting on the ground below 2040 rail at Left grid Pick cell.
%   2) t_pick..t_drop: Carried locked to the electromagnet end-effector face.
%   3) t > t_drop:   Released above Right grid Place cell and falls under gravity onto the ground.

if nargin < 8 || isempty(use_rail_pid)
    use_rail_pid = 0;
end
if nargin < 9 || isempty(z_rail_meas_mm)
    z_rail_meas_mm = 0.0;
end

t_pick    = pick_drop_s(1);
t_release = pick_drop_s(2);

% Pick pose on ground at t = t_pick
[Xp, Yp, Zp, ~, qp_cmd] = plan_trajectory_FFA(t_pick, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params);
[x_pick_pf, y_pick_pf, z_pick_pf] = ee_to_piece(Xp, Yp, Zp, qp_cmd(2), params);

% Drop floor (exact ground surface right below the 2040 rail)
[Xr, Yr, Zr, ~, qr_cmd] = plan_trajectory_FFA(t_release, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params);
q0_rel = compensated_q0(Xr, Yr, Zr, qr_cmd(2), use_rail_pid, z_rail_meas_mm, params);
[x_rel_pf, y_rel_pf, z_rel_pf] = ee_to_piece(Xr, Yr, Zr, q0_rel, params);
y_drop_floor = params.y_ground_mm;

if t < t_pick
    px_mm = x_pick_pf;
    py_mm = y_pick_pf;
    pz_mm = z_pick_pf;
elseif t <= t_release
    [X, Y, Z, ~, q_cmd] = plan_trajectory_FFA(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params);
    q0_use = compensated_q0(X, Y, Z, q_cmd(2), use_rail_pid, z_rail_meas_mm, params);
    [px_mm, py_mm, pz_mm] = ee_to_piece(X, Y, Z, q0_use, params);
else
    dt_fall = max(0.0, t - t_release);
    px_mm = x_rel_pf;
    pz_mm = z_rel_pf;
    py_mm = max(y_drop_floor, y_rel_pf - 0.5 * params.g * dt_fall * dt_fall);
end
end

function q0_use = compensated_q0(X_mm, Y_mm, Z_mm, q0_nom, use_rail_pid, z_rail_meas_mm, params)
q0_use = q0_nom;
if use_rail_pid ~= 0
    z_cand = min(max(z_rail_meas_mm, params.z_rail_min), params.z_rail_max);
    [~, th0_c, ~, ~, ~, q5_c, q7_c, ik_c] = IK(X_mm, Y_mm, Z_mm, z_cand, params);
    sep_c = q5_c - q7_c;
    if ik_c && (sep_c >= params.sep_min - 1e-9) && (sep_c <= params.sep_max + 1e-9)
        q0_use = params.s0 * th0_c;
    end
end
end

function [px, py, pz] = ee_to_piece(X_mm, Y_mm, Z_mm, q0_deg, params)
px = X_mm + params.pf_rel_ts_mm(1)*cosd(q0_deg) - params.pf_rel_ts_mm(3)*sind(q0_deg);
py = Y_mm + params.pf_rel_ts_mm(2);
pz = Z_mm + params.pf_rel_ts_mm(1)*sind(q0_deg) + params.pf_rel_ts_mm(3)*cosd(q0_deg);
end
