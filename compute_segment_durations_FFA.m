function [seg_durations, pick_drop_s, T_total] = compute_segment_durations_FFA(waypoints_xyz, t_start_hold, params)
% COMPUTE_SEGMENT_DURATIONS_FFA Distance- and actuator-bound quintic segment timing.
%   [seg_durations, pick_drop_s, T_total] = compute_segment_durations_FFA(waypoints_xyz, t_start_hold, params)
%   Computes minimum safe segment durations T_k >= traj_min_seg_s so that
%   quintic peak joint speeds, joint accelerations, and 3D Cartesian speed
%   stay within physical actuator bounds (including JGA25-370 250 RPM rail
%   no-load limit on the 16T GT2 pulley), then derives exact synchronized
%   [t_pick, t_release] and total cycle duration T_total.

if nargin < 3 || isempty(params)
    params = params_FFA();
end
if nargin < 2 || isempty(t_start_hold)
    t_start_hold = params.t_start_hold;
end

n_wp  = size(waypoints_xyz, 1);
n_seg = max(0, n_wp - 1);

% Solve IK for all waypoints: q = [z_rail_mm, th0_deg, th1_deg, a2_deg]
wp_q = zeros(n_wp, 4);
for i = 1:n_wp
    [zr, th0, th1, a2] = IK(waypoints_xyz(i,1), waypoints_xyz(i,2), waypoints_xyz(i,3), waypoints_xyz(i,4), params);
    wp_q(i, :) = [zr, th0, th1, a2];
end

% Exact C2 quintic peak velocity and acceleration factors
c_v = 1.875;                  % 15 / 8
c_a = 10.0 * sqrt(3.0) / 3.0; % ~5.7735027

seg_durations = zeros(1, n_seg);
for k = 1:n_seg
    dz_mm   = abs(wp_q(k + 1, 1) - wp_q(k, 1));
    dq0_deg = abs(wp_q(k + 1, 2) - wp_q(k, 2));
    dq5_deg = abs(wp_q(k + 1, 3) - wp_q(k, 3));
    dq7_deg = abs(wp_q(k + 1, 4) - wp_q(k, 4));

    dx_mm = waypoints_xyz(k + 1, 1) - waypoints_xyz(k, 1);
    dy_mm = waypoints_xyz(k + 1, 2) - waypoints_xyz(k, 2);
    dz_w  = waypoints_xyz(k + 1, 3) - waypoints_xyz(k, 3);
    dL_mm = sqrt(dx_mm * dx_mm + dy_mm * dy_mm + dz_w * dz_w);

    t_v_rail = (c_v * dz_mm)   / params.traj_vmax_rail_mms;
    t_v_q0   = (c_v * dq0_deg) / params.traj_vmax_q0_degs;
    t_v_q5   = (c_v * dq5_deg) / params.traj_vmax_arm_degs;
    t_v_q7   = (c_v * dq7_deg) / params.traj_vmax_arm_degs;
    t_v_cart = (c_v * dL_mm)   / params.traj_vmax_cart_mms;

    t_a_rail = sqrt((c_a * dz_mm)   / params.traj_amax_rail_mms2);
    t_a_q0   = sqrt((c_a * dq0_deg) / params.traj_amax_q0_degs2);
    t_a_q5   = sqrt((c_a * dq5_deg) / params.traj_amax_arm_degs2);
    t_a_q7   = sqrt((c_a * dq7_deg) / params.traj_amax_arm_degs2);

    T_k = max([params.traj_min_seg_s, ...
               t_v_rail, t_v_q0, t_v_q5, t_v_q7, t_v_cart, ...
               t_a_rail, t_a_q0, t_a_q5, t_a_q7]);
    % Round to nearest 0.01 s for crisp timing alignment
    seg_durations(k) = ceil(T_k * 100.0 - 1e-9) / 100.0;
end

if n_wp >= 6
    t_pick    = t_start_hold + seg_durations(1) + seg_durations(2);
    t_release = t_start_hold + sum(seg_durations(1:5));
else
    t_pick    = params.pick_drop_times_s(1);
    t_release = params.pick_drop_times_s(2);
end

pick_drop_s = [t_pick, t_release];
T_total     = t_start_hold + sum(seg_durations) + params.t_end_hold;
end
