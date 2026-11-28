function [X_mm, Y_mm, Z_mm, z_rail_mm, q_cmd, dq_cmd, ddq_cmd] = plan_trajectory_FFA(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params)
% PLAN_TRAJECTORY_FFA Joint-space (0) or Task-space straight-line (1) quintic planner.
%   [X_mm, Y_mm, Z_mm, z_rail_mm, q_cmd, dq_cmd, ddq_cmd] = ...
%       plan_trajectory_FFA(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, params)
%   Outputs q_cmd, dq_cmd, ddq_cmd = [z_rail_mm; th0_deg; th1_deg; a2_deg] (4x1).

if nargin < 6 || isempty(params)
    params = params_FFA();
end

q_cmd   = zeros(4, 1);
dq_cmd  = zeros(4, 1);
ddq_cmd = zeros(4, 1);

if interp_mode == 0
    % Mode 0: Joint-space quintic interpolation
    n_wp = size(waypoints_xyz_mm, 1);
    wp_q = zeros(n_wp, 4);
    for i = 1:n_wp
        [zr, th0, th1, a2] = IK(waypoints_xyz_mm(i,1), waypoints_xyz_mm(i,2), waypoints_xyz_mm(i,3), waypoints_xyz_mm(i,4), params);
        wp_q(i, :) = [zr, th0, th1, a2];
    end
    [q_row, dq_row, ddq_row] = quintic_traj(t, wp_q, seg_durations, t_start_hold);
    q_cmd(:)   = q_row(1, :);
    dq_cmd(:)  = dq_row(1, :);
    ddq_cmd(:) = ddq_row(1, :);
    [X_mm, Y_mm, Z_mm, ~, ~] = FK(q_cmd(1), q_cmd(2), q_cmd(3), q_cmd(4), params);
    z_rail_mm = q_cmd(1);
else
    % Mode 1: Task-space straight-line quintic interpolation (vertical plunges stay strictly vertical)
    [u, du, ~] = quintic_traj(t, waypoints_xyz_mm, seg_durations, t_start_hold);
    X_mm      = u(1, 1);
    Y_mm      = u(1, 2);
    Z_mm      = u(1, 3);
    z_rail_mm = u(1, 4);

    [q_cmd(:), dq_cmd(:)] = eval_task_state(u(1,:), du(1,:), params);

    % Numerical central difference for joint acceleration ddq_cmd
    dt = 1e-4;
    t_p = t + dt;
    t_m = max(0.0, t - dt);
    [u_p, du_p, ~] = quintic_traj(t_p, waypoints_xyz_mm, seg_durations, t_start_hold);
    [u_m, du_m, ~] = quintic_traj(t_m, waypoints_xyz_mm, seg_durations, t_start_hold);
    [~, dq_p] = eval_task_state(u_p(1,:), du_p(1,:), params);
    [~, dq_m] = eval_task_state(u_m(1,:), du_m(1,:), params);
    denom = max(1e-6, t_p - t_m);
    ddq_cmd(:) = (dq_p - dq_m) / denom;
end
end

function [q_vec, dq_vec] = eval_task_state(u, du, params)
[zr, th0, th1, a2] = IK(u(1), u(2), u(3), u(4), params);
q_vec = [zr; th0; th1; a2];
[J, ~, ~, ~, ~] = jacobian_FFA(zr, th0, th1, a2, params);
dq_rail = du(4);
v_rhs   = [du(1); du(2); du(3)] - J(:, 1) * dq_rail;
J_ang   = J(:, 2:4);
w_rad   = J_ang \ v_rhs;
dq_vec  = [dq_rail; w_rad * (180.0 / pi)];
end
