%% RUN_ALL_FFA Master validation, simulation, dynamics, workspace & payload sweep suite
%   Runs the complete FFA (Final Full Assembly) 4-DOF pipeline in millimeter units:
%   1. Loads CAD & calibrated parameters (`FA4_DataFile`, `params_FFA`)
%   2. Derives symbolic Euler-Lagrange dynamics (`euler_lagrange_FFA`) with switched payload
%   3. Validates analytical FK/IK & analytical spatial Jacobian (`jacobian_FFA`)
%   4. Runs zero-damping simulation (switched payload ON 5.0 s, OFF 11.5 s) & verifies < 5% E-L
%   5. Runs damped Joint-Space (Mode 0) vs. Task-Space (Mode 1) + 3D Workpiece Pick-Carry-Drop-Home check
%   6. Computes Full 3D Reachable Workspace & volume (mm^3) and runs 0-500 g Payload Sweep
%   7. Generates 10 vibrant color publication figures and prints PASS/FAIL verification tables

clear; clc; close all;
here = fileparts(mfilename('fullpath'));
cd(here);

FA4_DataFile;
params = params_FFA();
mdlName = 'FFA';

if ~exist(fullfile(here, [mdlName '.slx']), 'file')
    build_FFA();
end

% Sync user-editable Constant blocks from FFA.slx so UI edits propagate automatically
load_system(mdlName);
if ~isempty(find_system(mdlName, 'SearchDepth', 1, 'Name', 'Waypoints_XYZ_mm'))
    params.waypoints_xyz = eval(get_param([mdlName '/Waypoints_XYZ_mm'], 'Value'));
    params.seg_durations = eval(get_param([mdlName '/Seg_Durations_s'], 'Value'));
    params.t_start_hold  = eval(get_param([mdlName '/Start_Hold_s'], 'Value'));
    params.T_total       = params.t_start_hold + sum(params.seg_durations) + params.t_end_hold;
end
if ~isempty(find_system(mdlName, 'SearchDepth', 1, 'Name', 'Payload_Mass_g'))
    params.payload_mass_nom_g  = eval(get_param([mdlName '/Payload_Mass_g'], 'Value'));
    params.pick_drop_times_s   = eval(get_param([mdlName '/Pick_Release_s'], 'Value'));
    params.interp_mode_default = eval(get_param([mdlName '/Interp_Mode'], 'Value'));
end
if ~isempty(find_system(mdlName, 'SearchDepth', 1, 'Name', 'Use_Grid_Coords'))
    params.use_grid_coords_default = eval(get_param([mdlName '/Use_Grid_Coords'], 'Value'));
    params.pick_grid_default       = eval(get_param([mdlName '/Pick_Grid_Coord'],  'Value'));
    params.place_grid_default      = eval(get_param([mdlName '/Place_Grid_Coord'], 'Value'));
end
if ~isempty(find_system(mdlName, 'SearchDepth', 1, 'Name', 'Use_Rail_PID'))
    params.use_rail_pid_default = eval(get_param([mdlName '/Use_Rail_PID'], 'Value'));
end
if params.use_grid_coords_default ~= 0
    [params.waypoints_xyz, params.pick_cell_center_mm, params.place_cell_center_mm, ...
     params.seg_durations, params.pick_drop_times_s, params.T_total] = ...
        grid_to_waypoints_FFA(params.pick_grid_default, params.place_grid_default, params, params.t_start_hold);
    fprintf('Grid Mode Active: Pick [%d, %d, %d] -> Place [%d, %d, %d] | Cycle = %.2f s (Pick @ %.2f s, Drop @ %.2f s)\n', ...
        params.pick_grid_default(1), params.pick_grid_default(2), params.pick_grid_default(3), ...
        params.place_grid_default(1), params.place_grid_default(2), params.place_grid_default(3), ...
        params.T_total, params.pick_drop_times_s(1), params.pick_drop_times_s(2));
end

fprintf('========================================================================\n');
fprintf('  4-DOF PARALLEL-LINKAGE ARM: COMPLETE VALIDATION SUITE (mm UNITS)\n');
fprintf('========================================================================\n\n');

%% 1. Symbolic Euler-Lagrange Derivation (with Switched Payload Mass)
fprintf('[1/8] Deriving 2-DOF Euler-Lagrange dynamics with switched payload (N*mm)...\n');
euler_lagrange_FFA(params);
fprintf('      Generated compute_torques_EL.m & compute_torques_EL_raw.m\n\n');

%% 2. Analytical FK/IK Round-Trip & Jacobian Finite-Difference Check
fprintf('[2/8] Verifying FK/IK Round-Trip & Analytical Spatial Jacobian J(q)...\n');
[X_h, Y_h, Z_h, ~, val_h] = FK(params.z_rail_home, params.q0_home, params.th1_home, params.a2_home, params);
assert(val_h, 'CAD Home pose failed validity check!');

test_poses = [
    params.waypoints_xyz;
      0.0, 120.0, 250.0,   0.0;
    -80.0, 140.0, 550.0, 300.0;
    100.0, 100.0, 850.0, 650.0
];
max_ik_rt_mm = 0.0;
max_jac_err  = 0.0;
eps_r = 1e-6; eps_l = 1e-5;
for i = 1:size(test_poses, 1)
    Xt = test_poses(i, 1); Yt = test_poses(i, 2); Zt = test_poses(i, 3); zt = test_poses(i, 4);
    [zr, th0, th1, a2, ~, ~, ~, ok] = IK(Xt, Yt, Zt, zt, params);
    [Xf, Yf, Zf, ~, ok_fk] = FK(zr, th0, th1, a2, params);
    max_ik_rt_mm = max(max_ik_rt_mm, norm([Xf - Xt, Yf - Yt, Zf - Zt]));
    assert(ok && ok_fk, 'Test pose %d out of collision-free workspace!', i);

    [J, ~, ~, ~, ~] = jacobian_FFA(zr, th0, th1, a2, params);
    J_fd = zeros(3, 4);
    [Xp, Yp, Zp] = FK(zr + eps_l, th0, th1, a2, params);
    [Xm, Ym, Zm] = FK(zr - eps_l, th0, th1, a2, params);
    J_fd(:, 1) = ([Xp; Yp; Zp] - [Xm; Ym; Zm]) / (2 * eps_l);
    d_deg = eps_r * (180.0 / pi);
    for col = 2:4
        q_p = [th0, th1, a2]; q_m = q_p;
        q_p(col-1) = q_p(col-1) + d_deg; q_m(col-1) = q_m(col-1) - d_deg;
        [Xp, Yp, Zp] = FK(zr, q_p(1), q_p(2), q_p(3), params);
        [Xm, Ym, Zm] = FK(zr, q_m(1), q_m(2), q_m(3), params);
        J_fd(:, col) = ([Xp; Yp; Zp] - [Xm; Ym; Zm]) / (2 * eps_r);
    end
    max_jac_err = max(max_jac_err, max(abs(J(:) - J_fd(:))));
end
grid_pairs = {[-1, 1, 1], [1, 5, 12]; [1, 2, 4], [-1, 4, 9]; [-1, 6, 6], [1, 3, 2]};
for gIdx = 1:size(grid_pairs, 1)
    wp_g = grid_to_waypoints_FFA(grid_pairs{gIdx,1}, grid_pairs{gIdx,2}, params);
    for wRow = 1:size(wp_g, 1)
        [~, ~, ~, ~, ~, ~, ~, ok_g] = IK(wp_g(wRow,1), wp_g(wRow,2), wp_g(wRow,3), wp_g(wRow,4), params);
        assert(ok_g, 'Grid pair %d waypoint %d failed IK check!', gIdx, wRow);
    end
end
fprintf('      Calibrated Home Sensor (mm): X=%.4f, Y=%.4f, Z=%.4f\n', X_h, Y_h, Z_h);
fprintf('      Max IK/FK Round-Trip Error  : %.3e mm\n', max_ik_rt_mm);
fprintf('      Max Jacobian FD Error       : %.3e (mm, mm/rad)\n', max_jac_err);
fprintf('      Grid-to-Waypoint Solver     : PASS (3 multi-side grid pairs verified)\n');
assert(max_jac_err < 1e-6, 'Jacobian finite-difference check failed!');

scalePairs = {[1, 1, 1], [1, 1, 2]; [1, 4, 4], [1, 4, 5]; [1, 4, 4], [-1, 5, 10]; [-1, 6, 12], [1, 6, 1]};
T_scale = zeros(size(scalePairs, 1), 1);
for sIdx = 1:size(scalePairs, 1)
    [~, ~, ~, ~, ~, T_scale(sIdx)] = grid_to_waypoints_FFA(scalePairs{sIdx, 1}, scalePairs{sIdx, 2}, params, params.t_start_hold);
end
assert(all(diff(T_scale) > 0), 'Distance-scaled cycle times must strictly increase from adjacent-near to cross-grid!');
fprintf('      Distance-Scaled Cycle Times : [1,1,1]->[1,1,2]=%.2fs < [1,4,4]->[1,4,5]=%.2fs < [1,4,4]->[-1,5,10]=%.2fs < [-1,6,12]->[1,6,1]=%.2fs [PASS]\n\n', ...
    T_scale(1), T_scale(2), T_scale(3), T_scale(4));

%% 3. Zero-Damping Switched-Payload Validation (100 g ON @ t_pick, OFF @ t_release)
fprintf('[3/8] Running Zero-Damping Switched-Payload Simscape Cross-Validation (%.0f g)...\n', params.payload_mass_nom_g);
in0 = Simulink.SimulationInput(mdlName);
in0 = in0.setModelParameter('StopTime', num2str(max(60.0, params.T_total + 1.0), '%.6g'));
if ~isempty(find_system(mdlName, 'SearchDepth', 1, 'Name', 'Use_Rail_PID'))
    in0 = in0.setBlockParameter([mdlName '/Use_Rail_PID'], 'Value', '0');
end
in0 = in0.setVariable('params', params);
in0 = in0.setVariable('damping_scale', 0);
out0 = sim(in0);

t_grid = (0:0.005:params.T_total)';
[q_sim0, dq_sim0, ddq_sim0, ~, eff0, ~, pay0, ~, dc0] = extract_signals(out0, t_grid, params, 0);

q_el   = [deg2rad(q_sim0(:,3) + 90.0), deg2rad(q_sim0(:,4) + 90.0)];
dq_el  = [deg2rad(dq_sim0(:,3)),       deg2rad(dq_sim0(:,4))];
ddq_el = [deg2rad(ddq_sim0(:,3)),      deg2rad(ddq_sim0(:,4))];
tau_EL = compute_torques_EL(q_el, dq_el, ddq_el, params, pay0.m_g);

q4_el   = [q_sim0(:,1),  deg2rad(q_sim0(:,2)),  q_el];
dq4_el  = [dq_sim0(:,1), deg2rad(dq_sim0(:,2)), dq_el];
ddq4_el = [ddq_sim0(:,1),deg2rad(ddq_sim0(:,2)),ddq_el];
[~, tau_dc_EL] = compute_rail_EL(q4_el, dq4_el, ddq4_el, params, pay0.m_g);

tau_Sim_dc = dc0.t_dc_pulley_Nmm;
tau_Sim_5  = eff0.t5_Nmm;
tau_Sim_7  = eff0.t7_Nmm;

mask_dyn = t_grid >= 0.05;
err_dc_vec = abs(tau_dc_EL(mask_dyn) - tau_Sim_dc(mask_dyn));
err5_vec   = abs(tau_EL(mask_dyn, 1) - tau_Sim_5(mask_dyn));
err7_vec   = abs(tau_EL(mask_dyn, 2) - tau_Sim_7(mask_dyn));
rel_err_dc_pct = 100.0 * max(err_dc_vec) / max(abs(tau_Sim_dc(mask_dyn)));
rel_err5_pct   = 100.0 * max(err5_vec)   / max(abs(tau_Sim_5(mask_dyn)));
rel_err7_pct   = 100.0 * max(err7_vec)   / max(abs(tau_Sim_7(mask_dyn)));
rms_err_dc_pct = 100.0 * rms(err_dc_vec) / rms(tau_Sim_dc(mask_dyn));
rms_err5_pct   = 100.0 * rms(err5_vec)   / rms(tau_Sim_5(mask_dyn));
rms_err7_pct   = 100.0 * rms(err7_vec)   / rms(tau_Sim_7(mask_dyn));

t_stat = [0.25, params.T_total - 0.25];
stat_idx = arrayfun(@(ts) find(abs(t_grid - ts) == min(abs(t_grid - ts)), 1), t_stat);
dc_stat_denom = max(abs(tau_Sim_dc(stat_idx)));
if dc_stat_denom < 1e-6
    stat_err_dc_pct = 100.0 * max(abs(tau_dc_EL(stat_idx) - tau_Sim_dc(stat_idx))) / max(abs(tau_Sim_dc(mask_dyn)));
else
    stat_err_dc_pct = 100.0 * max(abs(tau_dc_EL(stat_idx) - tau_Sim_dc(stat_idx))) / dc_stat_denom;
end
stat_err5_pct = 100.0 * max(abs(tau_EL(stat_idx, 1) - tau_Sim_5(stat_idx))) / max(abs(tau_Sim_5(stat_idx)));
stat_err7_pct = 100.0 * max(abs(tau_EL(stat_idx, 2) - tau_Sim_7(stat_idx))) / max(abs(tau_Sim_7(stat_idx)));

fprintf('      JGA25-370 EL vs Simscape (Switched %.0fg): Peak = %.2f%%, RMS = %.2f%%, Static = %.2f%%\n', ...
    params.payload_mass_nom_g, rel_err_dc_pct, rms_err_dc_pct, stat_err_dc_pct);
fprintf('      Rev5      EL vs Simscape (Switched %.0fg): Peak = %.2f%%, RMS = %.2f%%, Static = %.2f%%\n', ...
    params.payload_mass_nom_g, rel_err5_pct, rms_err5_pct, stat_err5_pct);
fprintf('      Rev7      EL vs Simscape (Switched %.0fg): Peak = %.2f%%, RMS = %.2f%%, Static = %.2f%%\n\n', ...
    params.payload_mass_nom_g, rel_err7_pct, rms_err7_pct, stat_err7_pct);

%% 4. Realistic-Damping Joint-Space (Mode 0) & Task-Space (Mode 1) Runs
fprintf('[4/8] Running Damped Joint-Space (Mode 0) & Task-Space Straight-Line (Mode 1) (Use_Rail_PID=%d)...\n', params.use_rail_pid_default);
inJ = Simulink.SimulationInput(mdlName);
inJ = inJ.setModelParameter('StopTime', num2str(max(60.0, params.T_total + 1.0), '%.6g'));
inJ = inJ.setBlockParameter([mdlName '/Interp_Mode'], 'Value', '0');
inJ = inJ.setVariable('params', params);
inJ = inJ.setVariable('damping_scale', 1);
out = sim(inJ);
assert(abs(out.ee_pose.x_mm.Time(end) - params.T_total) < 0.02, 'Simulink auto-stop did not stop at dynamic T_total!');

inT = Simulink.SimulationInput(mdlName);
inT = inT.setModelParameter('StopTime', num2str(max(60.0, params.T_total + 1.0), '%.6g'));
inT = inT.setBlockParameter([mdlName '/Interp_Mode'], 'Value', '1');
inT = inT.setVariable('params', params);
inT = inT.setVariable('damping_scale', 1);
outT = sim(inT);

[q_sim, dq_sim, ~, ee, eff, traj, pay, pf, dc, pwr] = extract_signals(out, t_grid, params, 0);
[q_simT, dq_simT, ~, eeT, effT, trajT, ~, ~, dcT] = extract_signals(outT, t_grid, params, 1);

% Also capture PID-OFF baseline for DC motor comparison
inNoPid = inJ;
if ~isempty(find_system(mdlName, 'SearchDepth', 1, 'Name', 'Use_Rail_PID'))
    inNoPid = inNoPid.setBlockParameter([mdlName '/Use_Rail_PID'], 'Value', '0');
end
outNoPid = sim(inNoPid);
[~, ~, ~, ~, ~, ~, ~, ~, dcNoPid] = extract_signals(outNoPid, t_grid, params, 0);

% Verify v_ee = J(q)*dq in Task-Space mode against Transform Sensor velocity
v_jac_T = zeros(numel(t_grid), 3);
for k = 1:numel(t_grid)
    [Jk, ~] = jacobian_FFA(q_simT(k,1), q_simT(k,2), q_simT(k,3)+90.0, q_simT(k,4)+90.0, params);
    dq_rad = [dq_simT(k,1); deg2rad(dq_simT(k,2:4))'];
    v_jac_T(k, :) = (Jk * dq_rad).';
end
dt_g = t_grid(2) - t_grid(1);
v_sim_T = [gradient(eeT.x_mm, dt_g), gradient(eeT.y_mm, dt_g), gradient(eeT.z_mm, dt_g)];
vel_jac_rms_mms = rms(vecnorm(v_jac_T - v_sim_T, 2, 2));

% Measure lateral XZ deviation during vertical plunge segments (WP2->3 & WP5->6)
t_wps = [params.t_start_hold, params.t_start_hold + cumsum(params.seg_durations)];
mask_plunge1 = (t_grid >= t_wps(2)) & (t_grid <= t_wps(3));
mask_plunge2 = (t_grid >= t_wps(5)) & (t_grid <= t_wps(6));
bow_J_mm = max( ...
    max(hypot(ee.x_mm(mask_plunge1) - params.waypoints_xyz(2,1), ee.z_mm(mask_plunge1) - params.waypoints_xyz(2,3))), ...
    max(hypot(ee.x_mm(mask_plunge2) - params.waypoints_xyz(5,1), ee.z_mm(mask_plunge2) - params.waypoints_xyz(5,3))));
bow_T_mm = max( ...
    max(hypot(eeT.x_mm(mask_plunge1) - params.waypoints_xyz(2,1), eeT.z_mm(mask_plunge1) - params.waypoints_xyz(2,3))), ...
    max(hypot(eeT.x_mm(mask_plunge2) - params.waypoints_xyz(5,1), eeT.z_mm(mask_plunge2) - params.waypoints_xyz(5,3))));

% Verify physical 3D workpiece Pick, Carry, Gravity Drop, Empty Retract, and Return Home
t_pk = params.pick_drop_times_s(1);
t_dr = params.pick_drop_times_s(2);
mag_x_mm = ee.x_mm + params.pf_rel_ts_mm(1)*cosd(q_sim(:,2)) - params.pf_rel_ts_mm(3)*sind(q_sim(:,2));
mag_y_mm = ee.y_mm + params.pf_rel_ts_mm(2);
mag_z_mm = ee.z_mm + params.pf_rel_ts_mm(1)*sind(q_sim(:,2)) + params.pf_rel_ts_mm(3)*cosd(q_sim(:,2));
gap_vec_mm = vecnorm([pf.x_mm - mag_x_mm, pf.y_mm - mag_y_mm, pf.z_mm - mag_z_mm], 2, 2);
mask_carry = (t_grid >= t_pk + 0.01) & (t_grid <= t_dr - 0.01);
max_carry_slip_mm = max(gap_vec_mm(mask_carry));
idx_ret           = find(abs(t_grid - t_wps(7)) == min(abs(t_grid - t_wps(7))), 1);
retract_clear_mm  = mag_y_mm(idx_ret) - pf.y_mm(idx_ret);
home_ret_err_mm   = norm([ee.x_mm(end) - params.X_home, ee.y_mm(end) - params.Y_home, ee.z_mm(end) - params.Z_home]);

pos_err_mm   = vecnorm([ee.x_mm - traj.X_mm, ee.y_mm - traj.Y_mm, ee.z_mm - traj.Z_mm], 2, 2);
pos_errT_mm  = vecnorm([eeT.x_mm - trajT.X_mm, eeT.y_mm - trajT.Y_mm, eeT.z_mm - trajT.Z_mm], 2, 2);
max_track_err_mm  = max(pos_err_mm);
rms_track_err_mm  = rms(pos_err_mm);
max_track_errT_mm = max(pos_errT_mm);
max_tilt_deg      = max(abs(ee.q_tilt_deg));
max_tiltT_deg     = max(abs(eeT.q_tilt_deg));

wp_err_mm = zeros(numel(t_wps), 1);
for k = 1:numel(t_wps)
    idx_w = find(abs(t_grid - t_wps(k)) == min(abs(t_grid - t_wps(k))), 1);
    wp_err_mm(k) = norm([ee.x_mm(idx_w) - params.waypoints_xyz(k,1), ...
                         ee.y_mm(idx_w) - params.waypoints_xyz(k,2), ...
                         ee.z_mm(idx_w) - params.waypoints_xyz(k,3)]);
end

f_rail = eff.f_rail_N; t0_Nmm = eff.t0_Nmm; t5_Nmm = eff.t5_Nmm; t7_Nmm = eff.t7_Nmm;
t_dc_Nmm = dc.t_dc_Nmm;
peak_N      = max(abs(f_rail)); rms_N = rms(f_rail);
peaks_Nmm   = [max(abs(t0_Nmm)), max(abs(t5_Nmm)), max(abs(t7_Nmm))];
rms_Nmm     = [rms(t0_Nmm),      rms(t5_Nmm),      rms(t7_Nmm)];
peaks_kgfmm = peaks_Nmm * params.Nmm_to_kgfmm;
rms_kgfmm   = rms_Nmm   * params.Nmm_to_kgfmm;

peak_dc_Nmm   = max(abs(t_dc_Nmm));
rms_dc_Nmm    = rms(t_dc_Nmm);
peak_dc_kgfmm = peak_dc_Nmm * params.Nmm_to_kgfmm;
rms_dc_kgfmm  = rms_dc_Nmm  * params.Nmm_to_kgfmm;
peak_dc_rpm   = max(abs(dc.rpm_dc));
peak_dc_A     = max(abs(dc.i_dc_A));
rms_dc_A      = rms(dc.i_dc_A);
peak_dc_V     = max(abs(dc.v_dc_V));
peak_dc_nopid_Nmm = max(abs(dcNoPid.t_dc_Nmm));
rms_dc_nopid_Nmm  = rms(dcNoPid.t_dc_Nmm);

fprintf('      Joint-Space Track Max/RMS : %.4f / %.4f mm | Plunge XZ Bow = %.3f mm | Tilt = %.4f deg\n', ...
    max_track_err_mm, rms_track_err_mm, bow_J_mm, max_tilt_deg);
fprintf('      Task-Space  Track Max     : %.4f mm           | Plunge XZ Bow = %.3f mm | Tilt = %.4f deg\n', ...
    max_track_errT_mm, bow_T_mm, max_tiltT_deg);
fprintf('      3D Workpiece Carry Slip   : %.4f mm | Drop Height = 10.00 mm | Retract Clear = %.2f mm | Home Return Err = %.4f mm\n', ...
    max_carry_slip_mm, retract_clear_mm, home_ret_err_mm);
fprintf('      Jacobian v_ee vs Simscape : RMS = %.3f mm/s\n\n', vel_jac_rms_mms);

%% 5. Differential Kinematics, Manipulability & Full 3D Workspace Computation
fprintf('[5/8] Computing Manipulability Map & Full 3D Reachable Workspace (mm / mm^3)...\n');
[th1_g, a2_g] = meshgrid(25:1:163, -123:1:-17);
q5_g = th1_g - 90.0;
q7_g = a2_g - 90.0;
sep_g = q5_g - q7_g;
mask_sw   = true(size(q5_g));
mask_safe = (q5_g >= params.q5_min) & (q5_g <= params.q5_max) & ...
            (sep_g >= params.sep_min) & (sep_g <= params.sep_max);

r_all = params.r_ee + params.l1*cosd(th1_g) + params.l2*cosd(a2_g);
y_all = params.y_shoulder + params.y_ee + params.l1*sind(th1_g) + params.l2*sind(a2_g);

w_spatial_grid = zeros(size(th1_g));
for idx = find(mask_sw).'
    [~, ~, wm] = jacobian_FFA(0, 0, th1_g(idx), a2_g(idx), params);
    w_spatial_grid(idx) = wm;
end

r_safe = r_all(mask_safe); y_safe = y_all(mask_safe);
shp2d = alphaShape(r_safe, y_safe, 12.0);
area_rY_mm2 = area(shp2d);
[bf_2d, pts_2d] = boundaryFacets(shp2d);
r_bnd = pts_2d(bf_2d(:,1), 1);
y_bnd = pts_2d(bf_2d(:,1), 2);

gx = (-340:5:355)'; gy = (-60:5:210)';
[GX, GY] = ndgrid(gx, gy);
reach_xy = false(size(GX));
z_min_xy = inf(size(GX));
z_max_xy = -inf(size(GX));
th0_s = linspace(-90, 90, 73);
r_s = r_safe(1:3:end); y_s = y_safe(1:3:end);
[RS, TS] = ndgrid(r_s, th0_s);
YS = repmat(y_s, 1, numel(th0_s));
XS = params.x_turret + params.d_lat*cosd(TS) - RS.*sind(TS);
ZS = params.z_turret0 + params.d_lat*sind(TS) + RS.*cosd(TS);
ix = round((XS(:) - gx(1)) / 5.0) + 1;
iy = round((YS(:) - gy(1)) / 5.0) + 1;
inb = ix >= 1 & ix <= numel(gx) & iy >= 1 & iy <= numel(gy);
linIdx = sub2ind(size(GX), ix(inb), iy(inb));
zs_in = ZS(inb);
for m = 1:numel(linIdx)
    id = linIdx(m);
    reach_xy(id) = true;
    if zs_in(m) < z_min_xy(id), z_min_xy(id) = zs_in(m); end
    if zs_in(m) > z_max_xy(id), z_max_xy(id) = zs_in(m); end
end
z_span_xy = zeros(size(GX));
z_span_xy(reach_xy) = (z_max_xy(reach_xy) + params.z_rail_max) - z_min_xy(reach_xy);
vol_3d_mm3 = sum(z_span_xy(:)) * (5.0 * 5.0);

X_3d_min = min(XS(:)); X_3d_max = max(XS(:));
Y_3d_min = min(YS(:)); Y_3d_max = max(YS(:));
Z_3d_min = min(ZS(:)); Z_3d_max = max(ZS(:)) + params.z_rail_max;
fprintf('      2D Safe Area = %.1f mm^2 | 3D Swept Volume = %.3e mm^3\n', area_rY_mm2, vol_3d_mm3);
fprintf('      3D Bounds (mm): X=[%.1f, %.1f], Y=[%.1f, %.1f], Z=[%.1f, %.1f]\n\n', ...
    X_3d_min, X_3d_max, Y_3d_min, Y_3d_max, Z_3d_min, Z_3d_max);

%% 6. Switched Payload Sweep (0 g to 500 g) for Thermal Continuous Limit
fprintf('[6/8] Running Switched-Payload Sweep (0 g to 500 g, damping_scale = 1)...\n');
m_sweep_g = 0:50:500;
n_swp = numel(m_sweep_g);
in_swp(n_swp) = Simulink.SimulationInput(mdlName);
for i = 1:n_swp
    in_swp(i) = Simulink.SimulationInput(mdlName);
    in_swp(i) = in_swp(i).setModelParameter('StopTime', num2str(max(60.0, params.T_total + 1.0), '%.6g'));
    in_swp(i) = in_swp(i).setBlockParameter([mdlName '/Interp_Mode'], 'Value', '0');
    in_swp(i) = in_swp(i).setBlockParameter([mdlName '/Payload_Mass_g'], 'Value', num2str(m_sweep_g(i)));
    in_swp(i) = in_swp(i).setVariable('params', params);
    in_swp(i) = in_swp(i).setVariable('damping_scale', 1);
end
out_swp = sim(in_swp);

swp_peak_Nmm = zeros(n_swp, 4);
swp_rms_Nmm  = zeros(n_swp, 4);
for i = 1:n_swp
    [~, ~, ~, ~, eff_i, ~, ~, ~, dc_i] = extract_signals(out_swp(i), t_grid, params, 0);
    swp_peak_Nmm(i, :) = [max(abs(dc_i.t_dc_Nmm)), max(abs(eff_i.t0_Nmm)), max(abs(eff_i.t5_Nmm)), max(abs(eff_i.t7_Nmm))];
    swp_rms_Nmm(i, :)  = [rms(dc_i.t_dc_Nmm),      rms(eff_i.t0_Nmm),      rms(eff_i.t5_Nmm),      rms(eff_i.t7_Nmm)];
end

stall_Nmm    = params.mg995_stall_Nmm_4v8;
cont_Nmm     = params.mg995_cont_ratio * stall_Nmm;
dc_stall_Nmm = params.dc_stall_Nmm_12v;
dc_cont_Nmm  = params.dc_cont_ratio * dc_stall_Nmm;
max_rms_srv  = max(swp_rms_Nmm(:, 3:4), [], 2);
if any(max_rms_srv >= cont_Nmm) && any(max_rms_srv <= cont_Nmm)
    m_max_srv_g = interp1(max_rms_srv, m_sweep_g, cont_Nmm, 'linear');
else
    m_max_srv_g = NaN;
end
dc_rms_swp = swp_rms_Nmm(:, 1);
if any(dc_rms_swp >= dc_cont_Nmm) && any(dc_rms_swp <= dc_cont_Nmm)
    m_max_dc_g = interp1(dc_rms_swp, m_sweep_g, dc_cont_Nmm, 'linear');
else
    m_max_dc_g = inf;
end
m_max_cont_g = min(m_max_srv_g, m_max_dc_g);
fprintf('      Max Continuous Payload (MG995 40%% limit %.1f N*mm): %.1f g\n', cont_Nmm, m_max_srv_g);
fprintf('      JGA25-370 DC Motor @ 500 g: Peak = %.1f N*mm (%.1f%% Stall), RMS = %.1f N*mm (%.1f%% of %.1f N*mm Cont.)\n', ...
    swp_peak_Nmm(end, 1), 100.0 * swp_peak_Nmm(end, 1) / dc_stall_Nmm, ...
    swp_rms_Nmm(end, 1),  100.0 * swp_rms_Nmm(end, 1)  / dc_cont_Nmm, dc_cont_Nmm);
fprintf('      Peak Rev7 @ 500 g = %.1f N*mm (%.1f%% of %.1f N*mm Stall)\n\n', ...
    swp_peak_Nmm(end, 4), 100.0 * swp_peak_Nmm(end, 4) / stall_Nmm, stall_Nmm);

%% 7. Generate All 10 Rich-Color Publication-Ready Figures
fprintf('[7/8] Generating 10 high-contrast color figures (mm / N*mm / g / A / W / J)...\n');
set(0, 'DefaultFigureColor', 'w', 'DefaultAxesColor', 'w', ...
    'DefaultAxesXColor', 'k', 'DefaultAxesYColor', 'k', 'DefaultAxesZColor', 'k', ...
    'DefaultTextColor', 'k', 'DefaultAxesGridColor', [0.80, 0.80, 0.80], 'DefaultAxesGridAlpha', 0.8, ...
    'DefaultAxesFontSize', 10.5);

cBlue  = [0.00, 0.45, 0.74];
cRed   = [0.85, 0.16, 0.16];
cGreen = [0.05, 0.58, 0.30];
cAmber = [0.88, 0.52, 0.05];
cPurp  = [0.52, 0.18, 0.65];

[~, ~, th1_wp, a2_wp] = IK(params.waypoints_xyz(:,1), params.waypoints_xyz(:,2), params.waypoints_xyz(:,3), params.waypoints_xyz(:,4), params);
r_wp = params.r_ee + params.l1*cosd(th1_wp) + params.l2*cosd(a2_wp);
y_wp = params.y_shoulder + params.y_ee + params.l1*sind(th1_wp) + params.l2*sind(a2_wp);
r_traj = params.r_ee + params.l1*cosd(q_sim(:,3)+90) + params.l2*cosd(q_sim(:,4)+90);
y_traj = params.y_shoulder + params.y_ee + params.l1*sind(q_sim(:,3)+90) + params.l2*sind(q_sim(:,4)+90);

% --- Fig 1: 2D Workspace (Color) ---
fig1 = figure('Name', 'Workspace 2D', 'Position', [80, 80, 860, 560]);
hold on; grid on; box on;
scatter(r_all(mask_sw), y_all(mask_sw), 8, [0.84, 0.87, 0.92], 'filled', ...
    'DisplayName', 'CAD Hard Stops Only (Includes Singularity / Self-Collision)');
scatter(r_safe, y_safe, 11, [0.15, 0.58, 0.88], 'filled', ...
    'DisplayName', 'Safe Collision- & Singularity-Free Workspace');
plot(r_traj, y_traj, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Executed Trajectory Path');
plot(r_wp, y_wp, 'p', 'Color', cRed, 'MarkerSize', 10, 'MarkerFaceColor', [0.98 0.80 0.15], 'LineWidth', 1.3, 'DisplayName', 'Waypoints (1-8)');
wpAnnot = {1, '1,8: Home', [8, 6]; ...
           2, '2,4: Above Pick / Lift', [5, 8]; ...
           5, '5,7: Above Place / Retract', [5, -6]; ...
           3, '3: Ground Pick', [5, -4]; ...
           6, '6: Place / Drop', [5, 5]};
for k = 1:size(wpAnnot, 1)
    idx_w = wpAnnot{k, 1}; off_w = wpAnnot{k, 3};
    text(r_wp(idx_w) + off_w(1), y_wp(idx_w) + off_w(2), wpAnnot{k, 2}, ...
        'FontSize', 8.3, 'FontWeight', 'bold', 'BackgroundColor', 'w', 'Margin', 1);
end
xlabel('Radial Forward Reach r_{fwd} from Turret Axis (mm)', 'FontSize', 10.5, 'FontWeight', 'bold');
ylabel('Vertical Height Y (mm)', 'FontSize', 10.5, 'FontWeight', 'bold');
title('Collision-Free & Singularity-Free Reachable Workspace (r-Y Plane)', 'FontSize', 12, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 8.5);
exportgraphics(fig1, fullfile(here, 'fig1_workspace_FFA.png'), 'Resolution', 300);
savefig(fig1, fullfile(here, 'fig1_workspace_FFA.fig'));

% --- Fig 2: Kinematics Validation (Color) ---
fig2 = figure('Name', 'Kinematics Validation', 'Position', [100, 80, 920, 700]);
subplot(3,1,1); hold on; grid on; box on;
plot(t_grid, traj.X_mm, '--', 'Color', cRed,   'LineWidth', 1.7, 'DisplayName', 'X_{cmd}');
plot(t_grid, ee.x_mm,   '-',  'Color', cRed*0.75, 'LineWidth', 1.1, 'DisplayName', 'X_{Simscape}');
plot(t_grid, traj.Y_mm, '--', 'Color', cGreen, 'LineWidth', 1.7, 'DisplayName', 'Y_{cmd}');
plot(t_grid, ee.y_mm,   '-',  'Color', cGreen*0.75, 'LineWidth', 1.1, 'DisplayName', 'Y_{Simscape}');
plot(t_grid, traj.Z_mm, '--', 'Color', cBlue,  'LineWidth', 1.7, 'DisplayName', 'Z_{cmd}');
plot(t_grid, ee.z_mm,   '-',  'Color', cBlue*0.75, 'LineWidth', 1.1, 'DisplayName', 'Z_{Simscape}');
ylabel('Position (mm)', 'FontWeight', 'bold');
xlim([0, t_grid(end)]);
title('4-DOF Forward/Inverse Kinematics vs. Simscape Transform Sensor', 'FontSize', 11.5, 'FontWeight', 'bold');
legend('NumColumns', 3, 'Location', 'northwest', 'FontSize', 8.5);

subplot(3,1,2); hold on; grid on; box on;
plot(t_grid, pos_err_mm, '-', 'Color', cBlue, 'LineWidth', 1.6, 'DisplayName', '||p_{Sim} - p_{cmd}||_2');
yline(0.5, '--', 'Color', cRed, 'LineWidth', 1.4, 'DisplayName', '0.50 mm Target Limit');
ylabel('Error (mm)', 'FontWeight', 'bold');
xlim([0, t_grid(end)]);
title(sprintf('Euclidean Tracking Error (Max = %.4f mm, RMS = %.4f mm)', max_track_err_mm, rms_track_err_mm), 'FontSize', 10.5);
legend('Location', 'northeast', 'FontSize', 8.5);

subplot(3,1,3); hold on; grid on; box on;
plot(t_grid, ee.q_tilt_deg, '-', 'Color', cPurp, 'LineWidth', 1.6, 'DisplayName', 'End-Effector Tilt Deviation');
xlim([0, t_grid(end)]); ylim([-0.05, 0.05]); xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Tilt (deg)', 'FontWeight', 'bold');
title(sprintf('End-Effector Verticality Check (Max |q_{tilt}| = %.4f deg)', max_tilt_deg), 'FontSize', 10.5);
legend('Location', 'northeast', 'FontSize', 8.5);
exportgraphics(fig2, fullfile(here, 'fig2_kinematics_validation_FFA.png'), 'Resolution', 300);
savefig(fig2, fullfile(here, 'fig2_kinematics_validation_FFA.fig'));

% --- Fig 3: Trajectory Profiles (Color) ---
fig3 = figure('Name', 'Trajectory Profiles', 'Position', [120, 80, 980, 740]);
jointLabels = {'Prismatic z_{rail} (mm)', 'Turret q_0 (deg)', 'Shoulder q_5 (deg)', 'Crank q_7 (deg)'};
velLabels   = {'v_{rail} (mm/s)', '\omega_0 (deg/s)', '\omega_5 (deg/s)', '\omega_7 (deg/s)'};
accLabels   = {'a_{rail} (mm/s^2)', '\alpha_0 (deg/s^2)', '\alpha_5 (deg/s^2)', '\alpha_7 (deg/s^2)'};
for j = 1:4
    subplot(3, 4, j); hold on; grid on; box on;
    plot(t_grid, traj.q_cmd(:, j), 'k--', 'LineWidth', 1.4);
    plot(t_grid, q_sim(:, j),      '-',   'Color', cBlue, 'LineWidth', 1.2);
    for tw = t_wps, xline(tw, ':', 'Color', [0.7, 0.7, 0.7]); end
    xlim([0, t_grid(end)]);
    title(jointLabels{j}, 'FontSize', 9.5, 'FontWeight', 'bold');
    if j == 1, ylabel('Position', 'FontWeight', 'bold'); legend('Cmd', 'Sim', 'Location', 'best', 'FontSize', 7.5); end
    subplot(3, 4, 4 + j); hold on; grid on; box on;
    plot(t_grid, traj.dq_cmd(:, j), 'k--', 'LineWidth', 1.4);
    plot(t_grid, dq_sim(:, j),      '-',   'Color', cGreen, 'LineWidth', 1.2);
    for tw = t_wps, xline(tw, ':', 'Color', [0.7, 0.7, 0.7]); end
    xlim([0, t_grid(end)]);
    title(velLabels{j}, 'FontSize', 9.5);
    if j == 1, ylabel('Velocity', 'FontWeight', 'bold'); end
    subplot(3, 4, 8 + j); hold on; grid on; box on;
    plot(t_grid, traj.ddq_cmd(:, j), '-', 'Color', cAmber, 'LineWidth', 1.4);
    for tw = t_wps, xline(tw, ':', 'Color', [0.7, 0.7, 0.7]); end
    xlim([0, t_grid(end)]);
    title(accLabels{j}, 'FontSize', 9.5); xlabel('Time (s)', 'FontSize', 9);
    if j == 1, ylabel('Acceleration', 'FontWeight', 'bold'); end
end
sgtitle('Quintic Polynomial Trajectory Profiles Across All 4 Active Joints', 'FontSize', 12.5, 'FontWeight', 'bold');
exportgraphics(fig3, fullfile(here, 'fig3_trajectory_profiles_FFA.png'), 'Resolution', 300);
savefig(fig3, fullfile(here, 'fig3_trajectory_profiles_FFA.fig'));

% --- Fig 4: Switched-Payload Euler-Lagrange Cross-Validation (Color) ---
fig4 = figure('Name', 'Dynamics Cross-Validation', 'Position', [140, 60, 920, 780]);
subplot(4,1,1); hold on; grid on; box on;
plot(t_grid, tau_Sim_dc, '-', 'Color', [0.20, 0.60, 0.90], 'LineWidth', 2.2, 'DisplayName', 'Simscape \tau_{dc} (Zero Damping)');
plot(t_grid, tau_dc_EL, '--', 'Color', cRed, 'LineWidth', 1.5, 'DisplayName', 'Analytical E-L \tau_{dc} (16T GT2)');
xline(t_pk, ':', 'Color', cGreen, 'LineWidth', 1.5, 'DisplayName', sprintf('Pick ON (%.2f s)', t_pk));
xline(t_dr, ':', 'Color', cAmber, 'LineWidth', 1.5, 'DisplayName', sprintf('Release OFF (%.2f s)', t_dr));
ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
xlim([0, t_grid(end)]);
title(sprintf('JGA25-370 Rail DC Motor (16T GT2, %.0f g Payload) Validation (Peak Err = %.2f%%, RMS = %.2f%%)', ...
    params.payload_mass_nom_g, rel_err_dc_pct, rms_err_dc_pct), 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 7.5);

subplot(4,1,2); hold on; grid on; box on;
plot(t_grid, tau_Sim_5, '-', 'Color', [0.20, 0.60, 0.90], 'LineWidth', 2.2, 'DisplayName', 'Simscape \tau_5 (Zero Damping)');
plot(t_grid, tau_EL(:,1), '--', 'Color', cRed, 'LineWidth', 1.5, 'DisplayName', 'Analytical E-L \tau_5 (Switched Payload)');
xline(t_pk, ':', 'Color', cGreen, 'LineWidth', 1.5, 'HandleVisibility', 'off');
xline(t_dr, ':', 'Color', cAmber, 'LineWidth', 1.5, 'HandleVisibility', 'off');
ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
xlim([0, t_grid(end)]);
title(sprintf('Revolute5 (Shoulder, %.0f g Payload) Torque Validation (Peak Err = %.2f%%, RMS = %.2f%%)', ...
    params.payload_mass_nom_g, rel_err5_pct, rms_err5_pct), 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 7.5);

subplot(4,1,3); hold on; grid on; box on;
plot(t_grid, tau_Sim_7, '-', 'Color', [0.20, 0.60, 0.90], 'LineWidth', 2.2, 'DisplayName', 'Simscape \tau_7 (Zero Damping)');
plot(t_grid, tau_EL(:,2), '--', 'Color', cRed, 'LineWidth', 1.5, 'DisplayName', 'Analytical E-L \tau_7 (Switched Payload)');
xline(t_pk, ':', 'Color', cGreen, 'LineWidth', 1.5, 'HandleVisibility', 'off');
xline(t_dr, ':', 'Color', cAmber, 'LineWidth', 1.5, 'HandleVisibility', 'off');
ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
xlim([0, t_grid(end)]);
title(sprintf('Revolute7 (Crank, %.0f g Payload) Torque Validation (Peak Err = %.2f%%, RMS = %.2f%%)', ...
    params.payload_mass_nom_g, rel_err7_pct, rms_err7_pct), 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 7.5);

subplot(4,1,4); hold on; grid on; box on;
plot(t_grid, tau_dc_EL - tau_Sim_dc, '-', 'Color', cGreen, 'LineWidth', 1.4, 'DisplayName', '\Delta\tau_{dc} (N\cdotmm)');
plot(t_grid, tau_EL(:,1) - tau_Sim_5, '-', 'Color', cBlue, 'LineWidth', 1.4, 'DisplayName', '\Delta\tau_5 (N\cdotmm)');
plot(t_grid, tau_EL(:,2) - tau_Sim_7, '-', 'Color', cRed,  'LineWidth', 1.4, 'DisplayName', '\Delta\tau_7 (N\cdotmm)');
xline(t_pk, ':', 'Color', cGreen, 'LineWidth', 1.5, 'HandleVisibility', 'off');
xline(t_dr, ':', 'Color', cAmber, 'LineWidth', 1.5, 'HandleVisibility', 'off');
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Error (N\cdotmm)', 'FontWeight', 'bold');
title('Torque Residual (\tau_{EL} - \tau_{Simscape})', 'FontSize', 10);
legend('Location', 'best', 'FontSize', 7.5);
exportgraphics(fig4, fullfile(here, 'fig4_dynamics_validation_FFA.png'), 'Resolution', 300);
savefig(fig4, fullfile(here, 'fig4_dynamics_validation_FFA.fig'));

% --- Fig 5: Actuator Sizing Summary (All 4 Motors: JGA25-370 DC + 3 MG995 Servos) ---
fig5 = figure('Name', 'Actuator Sizing', 'Position', [160, 80, 980, 640]);
subplot(2,2,1); hold on; grid on; box on;
plot(t_grid, t_dc_Nmm, '-', 'Color', cBlue, 'LineWidth', 1.6, 'DisplayName', 'JGA25-370 Shaft Torque');
yline(dc_stall_Nmm, 'k--', 'LineWidth', 1.2, 'DisplayName', sprintf('12V Stall (%.1f N\\cdotmm)', dc_stall_Nmm));
yline(-dc_stall_Nmm, 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(dc_cont_Nmm, '-.', 'Color', cPurp, 'LineWidth', 1.2, 'DisplayName', sprintf('40%% Cont. (%.1f N\\cdotmm)', dc_cont_Nmm));
yline(-dc_cont_Nmm, '-.', 'Color', cPurp, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
title(sprintf('JGA25-370 DC Motor (16T GT2: Pk=%.1f, RMS=%.1f N\\cdotmm, %.0f RPM)', peak_dc_Nmm, rms_dc_Nmm, peak_dc_rpm), 'FontSize', 9.5);
legend('Location', 'best', 'FontSize', 7.5);

subplot(2,2,2); hold on; grid on; box on;
plot(t_grid, t0_Nmm, '-', 'Color', cGreen, 'LineWidth', 1.4, 'DisplayName', 'Revolute (Turret)');
plot(t_grid, t5_Nmm, '-', 'Color', cBlue,  'LineWidth', 1.6, 'DisplayName', 'Revolute5 (Shoulder)');
plot(t_grid, t7_Nmm, '-', 'Color', cRed,   'LineWidth', 1.6, 'DisplayName', 'Revolute7 (Crank)');
yline(stall_Nmm, 'k--', 'LineWidth', 1.2, 'DisplayName', sprintf('MG995 Stall (%.1f N\\cdotmm)', stall_Nmm));
yline(-stall_Nmm, 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(cont_Nmm, '-.', 'Color', cPurp, 'LineWidth', 1.2, 'DisplayName', sprintf('40%% Cont. (%.1f N\\cdotmm)', cont_Nmm));
yline(-cont_Nmm, '-.', 'Color', cPurp, 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
title(sprintf('MG995 Revolute Torques (Damped, %.0f g Payload)', params.payload_mass_nom_g), 'FontSize', 9.5);
legend('Location', 'best', 'FontSize', 7.5);

subplot(2,2,[3 4]); hold on; grid on; box on;
allPeaks = [peak_dc_Nmm, peaks_Nmm];
allRms   = [rms_dc_Nmm,  rms_Nmm];
barData  = [allPeaks(:), allRms(:)];
bBar = bar(barData);
bBar(1).FaceColor = [0.16, 0.44, 0.78]; bBar(2).FaceColor = [0.35, 0.72, 0.45];
hStallDC = plot([0.60, 1.40], [dc_stall_Nmm, dc_stall_Nmm], '--', 'Color', cAmber, 'LineWidth', 1.7);
hContDC  = plot([0.60, 1.40], [dc_cont_Nmm,  dc_cont_Nmm],  '-.', 'Color', cGreen, 'LineWidth', 1.7);
hStallSv = plot([1.60, 4.40], [stall_Nmm,    stall_Nmm],    '--', 'Color', cRed,   'LineWidth', 1.5);
hContSv  = plot([1.60, 4.40], [cont_Nmm,     cont_Nmm],     '-.', 'Color', cPurp,  'LineWidth', 1.5);
set(gca, 'XTick', 1:4, 'XTickLabel', {'JGA25-370 (Rail DC)', 'Revolute (Turret Yaw)', 'Revolute5 (Shoulder)', 'Revolute7 (Rear Crank)'});
ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
title(sprintf('4-Actuator Peak & RMS Torque Sizing (Damped, %.0f g Switched Payload)', params.payload_mass_nom_g), 'FontSize', 10.5, 'FontWeight', 'bold');
legend([bBar(1), bBar(2), hStallDC, hContDC, hStallSv, hContSv], ...
    {'Peak Torque', 'RMS Torque', ...
     sprintf('JGA25-370 Stall (%.1f N\\cdotmm)', dc_stall_Nmm), ...
     sprintf('JGA25-370 40%% Cont. (%.1f N\\cdotmm)', dc_cont_Nmm), ...
     sprintf('MG995 Stall (%.1f N\\cdotmm)', stall_Nmm), ...
     sprintf('MG995 40%% Cont. (%.1f N\\cdotmm)', cont_Nmm)}, ...
    'Location', 'northwest', 'FontSize', 7.8, 'NumColumns', 2);
for k = 1:4
    text(k - 0.14, allPeaks(k) + 28, sprintf('%.1f', allPeaks(k)), 'HorizontalAlignment', 'center', 'FontSize', 8.3, 'FontWeight', 'bold');
    text(k + 0.14, allRms(k)   + 28, sprintf('%.1f', allRms(k)),   'HorizontalAlignment', 'center', 'FontSize', 8.3);
end
ylim([0, max(stall_Nmm * 1.22, max(allPeaks) * 1.22)]);
sgtitle('4-Actuator Effort & JGA25-370 / MG995 Sizing Summary', 'FontSize', 12.5, 'FontWeight', 'bold');
exportgraphics(fig5, fullfile(here, 'fig5_actuator_sizing_FFA.png'), 'Resolution', 300);
savefig(fig5, fullfile(here, 'fig5_actuator_sizing_FFA.fig'));

% --- Fig 6: Differential Kinematics & Loop-2 Singularity Analysis (Color) ---
fig6 = figure('Name', 'Manipulability & Singularity', 'Position', [120, 90, 1020, 440]);
subplot(1, 2, 1); hold on; grid on; box on;
scatter(r_all(mask_sw), y_all(mask_sw), 8, [0.87, 0.89, 0.92], 'filled', 'DisplayName', 'Outside Safe Bounds');
scatter(r_safe, y_safe, 14, w_spatial_grid(mask_safe), 'filled', 'DisplayName', 'Safe Manipulability w(q)');
colormap(gca, parula(256));
cb = colorbar; cb.Label.String = 'Spatial Manipulability w(q) = \surd det(JJ^T)'; cb.Label.FontWeight = 'bold';
plot(r_traj, y_traj, '-', 'Color', cRed, 'LineWidth', 2.0, 'DisplayName', 'Executed Path');
xlabel('Radial Forward Reach r_{fwd} (mm)', 'FontWeight', 'bold');
ylabel('Vertical Height Y (mm)', 'FontWeight', 'bold');
title('Yoshikawa Manipulability Map w(q) in (r_{fwd}, Y) Plane', 'FontSize', 10.5, 'FontWeight', 'bold');
legend('Location', 'southwest', 'FontSize', 7.5);

subplot(1, 2, 2); hold on; grid on; box on;
q5_sweep = linspace(-65, 73, 300);
th1_sweep = q5_sweep + 90.0;
sin_l2 = abs(sind(params.psi_loop2_deg - th1_sweep));
mag_l2 = min(10.0, 1.0 ./ max(1e-3, sin_l2));
yyaxis left
plot(q5_sweep, sin_l2, '-', 'Color', cBlue, 'LineWidth', 1.8);
ylabel('Loop-2 Transmission Angle |sin(\gamma_{Loop2})|', 'FontWeight', 'bold');
ylim([0, 1.1]); set(gca, 'YColor', cBlue);
yyaxis right
plot(q5_sweep, mag_l2, '--', 'Color', cRed, 'LineWidth', 1.6);
ylabel('Internal Force Magnification 1 / |sin(\gamma_{Loop2})|', 'FontWeight', 'bold');
ylim([0, 10]); set(gca, 'YColor', cRed);
xline(params.q5_max, '-.', 'Color', cGreen, 'LineWidth', 1.6);
xline(params.psi_loop2_deg - 90.0, ':', 'Color', [0.45 0 0], 'LineWidth', 1.9);
text(params.q5_max - 3, 9.2, 'Guard Cutoff q_5 \leq +35 deg', 'HorizontalAlignment', 'right', 'FontSize', 8.5, 'FontWeight', 'bold', 'Color', cGreen, 'BackgroundColor', 'w', 'Margin', 1);
text(params.psi_loop2_deg - 90.0 - 3, 7.6, 'Loop-2 Collinear (+55 deg)', 'HorizontalAlignment', 'right', 'FontSize', 8.5, 'Color', [0.55 0 0], 'BackgroundColor', 'w', 'Margin', 1);
xlabel('Shoulder Angle q_5 (deg)', 'FontWeight', 'bold');
title('Loop-2 Singularity Guard: Transmission vs. Force Blow-Up', 'FontSize', 10.5, 'FontWeight', 'bold');
sgtitle('Differential Kinematics (Jacobian J(q)) & Singularity Avoidance', 'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig6, fullfile(here, 'fig6_manipulability_FFA.png'), 'Resolution', 300);
savefig(fig6, fullfile(here, 'fig6_manipulability_FFA.fig'));

% --- Fig 7: Joint-Space vs. Task-Space Straight-Line Comparison (Color) ---
fig7 = figure('Name', 'Task vs Joint Space', 'Position', [130, 90, 1020, 460]);
subplot(1, 3, 1); hold on; grid on; box on;
plot(ee.z_mm(mask_plunge1),  ee.y_mm(mask_plunge1),  '--', 'Color', cAmber, 'LineWidth', 1.8, 'DisplayName', sprintf('Joint-Space (Bow=%.2f mm)', bow_J_mm));
plot(eeT.z_mm(mask_plunge1), eeT.y_mm(mask_plunge1), '-',  'Color', cBlue,  'LineWidth', 2.2, 'DisplayName', sprintf('Task-Space (Bow=%.2f mm)', bow_T_mm));
plot(params.waypoints_xyz(2:3, 3), params.waypoints_xyz(2:3, 2), 'o', 'Color', cRed, 'MarkerFaceColor', 'w', 'MarkerSize', 7, 'LineWidth', 1.4, 'DisplayName', 'WP2 -> WP3');
xlabel('World Z (mm)', 'FontWeight', 'bold'); ylabel('World Y (mm)', 'FontWeight', 'bold');
title('WP2 \rightarrow WP3 Vertical Plunge', 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 7.5);

subplot(1, 3, 2); hold on; grid on; box on;
d_g = params.grid_cell_mm;
z_grid = params.grid_z_min_mm + (0:params.grid_nz) * d_g;
xL_grid = params.rail_x_span_mm(1) - (0:params.grid_nx) * d_g;
xR_grid = params.rail_x_span_mm(2) + (0:params.grid_nx) * d_g;
for jz = 1:numel(z_grid)
    plot([z_grid(jz) z_grid(jz)], [xL_grid(end) xL_grid(1)], '-', 'Color', [0.80 0.82 0.85], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    plot([z_grid(jz) z_grid(jz)], [xR_grid(1) xR_grid(end)], '-', 'Color', [0.80 0.82 0.85], 'LineWidth', 0.6, 'HandleVisibility', 'off');
end
for ix = 1:numel(xL_grid)
    plot([z_grid(1) z_grid(end)], [xL_grid(ix) xL_grid(ix)], '-', 'Color', [0.80 0.82 0.85], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    plot([z_grid(1) z_grid(end)], [xR_grid(ix) xR_grid(ix)], '-', 'Color', [0.80 0.82 0.85], 'LineWidth', 0.6, 'HandleVisibility', 'off');
end
patch([params.rail_z_span_mm(1) params.rail_z_span_mm(2) params.rail_z_span_mm(2) params.rail_z_span_mm(1)], ...
      [params.rail_x_span_mm(1) params.rail_x_span_mm(1) params.rail_x_span_mm(2) params.rail_x_span_mm(2)], ...
      [0.35 0.38 0.42], 'EdgeColor', 'none', 'FaceAlpha', 0.85, 'DisplayName', '2040 Rail');
pkc = params.pick_cell_center_mm; plc = params.place_cell_center_mm;
patch([pkc(3)-20 pkc(3)+20 pkc(3)+20 pkc(3)-20], [pkc(1)-20 pkc(1)-20 pkc(1)+20 pkc(1)+20], ...
      params.piece_pastel_rgb, 'EdgeColor', cGreen, 'LineWidth', 1.3, ...
      'DisplayName', sprintf('Pick [%d,%d,%d] / Place [%d,%d,%d]', params.pick_grid_default, params.place_grid_default));
patch([plc(3)-20 plc(3)+20 plc(3)+20 plc(3)-20], [plc(1)-20 plc(1)-20 plc(1)+20 plc(1)+20], ...
      params.piece_pastel_rgb, 'EdgeColor', cGreen, 'LineWidth', 1.3, 'HandleVisibility', 'off');
text(pkc(3) + 26, pkc(1), sprintf('Pick [%d,%d,%d]', params.pick_grid_default), 'FontSize', 8.5, 'FontWeight', 'bold', 'Color', cGreen*0.8, 'BackgroundColor', 'w', 'Margin', 1);
text(plc(3) - 26, plc(1), sprintf('Place [%d,%d,%d]', params.place_grid_default), 'FontSize', 8.5, 'FontWeight', 'bold', 'Color', cGreen*0.8, 'HorizontalAlignment', 'right', 'BackgroundColor', 'w', 'Margin', 1);
plot(ee.z_mm,  ee.x_mm,  '--', 'Color', cAmber, 'LineWidth', 1.6, 'DisplayName', 'Joint-Space Path');
plot(eeT.z_mm, eeT.x_mm, '-',  'Color', cBlue,  'LineWidth', 2.0, 'DisplayName', 'Task-Space Straight-Line');
plot(params.waypoints_xyz(:,3), params.waypoints_xyz(:,1), 'o', 'Color', cRed, 'MarkerFaceColor', [0.98 0.80 0.15], 'MarkerSize', 6, 'DisplayName', 'Waypoints 1-8');
xlabel('World Z (mm)', 'FontWeight', 'bold'); ylabel('World X (mm)', 'FontWeight', 'bold');
title('Top-Down (Z, X) & Dual 8x12 Grid', 'FontSize', 10.5, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 7.5);

subplot(1, 3, 3); hold on; grid on; box on;
plot(t_grid, dc.t_dc_Nmm,  '--', 'Color', cGreen, 'LineWidth', 1.4, 'DisplayName', 'Joint \tau_{dc}');
plot(t_grid, dcT.t_dc_Nmm, '-',  'Color', cGreen*0.75, 'LineWidth', 1.6, 'DisplayName', 'Task \tau_{dc}');
plot(t_grid, eff.t5_Nmm,  '--', 'Color', cBlue,  'LineWidth', 1.5, 'DisplayName', 'Joint \tau_5');
plot(t_grid, effT.t5_Nmm, '-',  'Color', cBlue*0.75, 'LineWidth', 1.7, 'DisplayName', 'Task \tau_5');
plot(t_grid, eff.t7_Nmm,  '--', 'Color', cRed,   'LineWidth', 1.5, 'DisplayName', 'Joint \tau_7');
plot(t_grid, effT.t7_Nmm, '-',  'Color', cRed*0.75, 'LineWidth', 1.7, 'DisplayName', 'Task \tau_7');
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
title('Actuator Torque Comparison', 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'best', 'FontSize', 7.0, 'NumColumns', 2);
sgtitle('Joint-Space (Mode 0) vs. Task-Space Straight-Line (Mode 1) Quintic Planner', 'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig7, fullfile(here, 'fig7_task_vs_joint_space_FFA.png'), 'Resolution', 300);
savefig(fig7, fullfile(here, 'fig7_task_vs_joint_space_FFA.fig'));

% --- Fig 8: Full 3D Reachable Workspace (Color) ---
fig8 = figure('Name', 'Full 3D Workspace', 'Position', [110, 70, 1080, 480]);
subplot(1, 2, 1); hold on; grid on; box on;
z_ribs = linspace(params.z_rail_min, params.z_rail_max, 5);
for zr_i = z_ribs
    th0_rib = linspace(-90, 90, 25);
    [RB2, TH2] = ndgrid(r_bnd, th0_rib);
    YB2 = repmat(y_bnd, 1, numel(th0_rib));
    X2 = params.x_turret + params.d_lat*cosd(TH2) - RB2.*sind(TH2);
    Z2 = params.z_turret0 + zr_i + params.d_lat*sind(TH2) + RB2.*cosd(TH2);
    scatter3(Z2(1:4:end), X2(1:4:end), YB2(1:4:end), 5, [0.55, 0.78, 0.94], 'filled', 'HandleVisibility', 'off');
end
for zr_end = [params.z_rail_min, params.z_rail_max]
    for th_r = [-90, -45, 0, 45, 90]
        xr = params.x_turret + params.d_lat*cosd(th_r) - r_bnd.*sind(th_r);
        zr = params.z_turret0 + zr_end + params.d_lat*sind(th_r) + r_bnd.*cosd(th_r);
        plot3(zr, xr, y_bnd, '-', 'Color', [0.10, 0.38, 0.68], 'LineWidth', 0.9, 'HandleVisibility', 'off');
    end
end
plot3(params.z_turret0 + [0, params.z_rail_max], [params.x_turret, params.x_turret], [params.y_ground_mm+20, params.y_ground_mm+20], ...
    'k-', 'LineWidth', 4.0, 'DisplayName', '2040 Linear Rail (890 mm)');
plot3(ee.z_mm, ee.x_mm, ee.y_mm, '-', 'Color', cRed, 'LineWidth', 2.2, 'DisplayName', 'Executed 3D Path');
plot3(params.waypoints_xyz(:,3), params.waypoints_xyz(:,1), params.waypoints_xyz(:,2), ...
    'o', 'Color', cRed, 'MarkerSize', 6, 'MarkerFaceColor', [0.98 0.80 0.15], 'LineWidth', 1.3, 'DisplayName', 'Waypoints 1-8');
xlabel('World Z (mm)', 'FontWeight', 'bold'); ylabel('World X (mm)', 'FontWeight', 'bold'); zlabel('World Y (mm)', 'FontWeight', 'bold');
title(sprintf('3D Workspace Envelope (Vol = %.3e mm^3)', vol_3d_mm3), 'FontSize', 10.5, 'FontWeight', 'bold');
view(38, 22); legend('Location', 'northeast', 'FontSize', 7.5);

subplot(1, 2, 2); hold on; grid on; box on;
z_bins = (-50:10:1300)'; x_bins = (-350:10:360)';
[ZB, XB] = ndgrid(z_bins, x_bins);
y_top = nan(size(ZB));
for zr_i = linspace(params.z_rail_min, params.z_rail_max, 19)
    Z_all_slice = ZS(:) + zr_i;
    iz = round((Z_all_slice - z_bins(1)) / 10.0) + 1;
    ix2 = round((XS(:) - x_bins(1)) / 10.0) + 1;
    okb = iz >= 1 & iz <= numel(z_bins) & ix2 >= 1 & ix2 <= numel(x_bins);
    ids = sub2ind(size(ZB), iz(okb), ix2(okb));
    ys_in = YS(okb);
    for m = 1:numel(ids)
        id = ids(m);
        if isnan(y_top(id)) || ys_in(m) > y_top(id), y_top(id) = ys_in(m); end
    end
end
contourf(ZB, XB, y_top, 10, 'LineColor', [0.25 0.25 0.30], 'HandleVisibility', 'off');
colormap(gca, parula(256));
cb2 = colorbar; cb2.Label.String = 'Max Reachable Height Y_{max} (mm)'; cb2.Label.FontWeight = 'bold';
plot([z_grid(1) z_grid(end) z_grid(end) z_grid(1) z_grid(1)], [xL_grid(end) xL_grid(end) xL_grid(1) xL_grid(1) xL_grid(end)], ...
    '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.1, 'DisplayName', '8x12 Ground Grids');
plot([z_grid(1) z_grid(end) z_grid(end) z_grid(1) z_grid(1)], [xR_grid(1) xR_grid(1) xR_grid(end) xR_grid(end) xR_grid(1)], ...
    '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.1, 'HandleVisibility', 'off');
plot(ee.z_mm, ee.x_mm, '-', 'Color', cRed, 'LineWidth', 2.2, 'DisplayName', 'Executed Path');
plot(params.waypoints_xyz(:,3), params.waypoints_xyz(:,1), 'o', 'Color', cRed, 'MarkerFaceColor', [0.98 0.80 0.15], 'MarkerSize', 6, 'DisplayName', 'WP 1-8');
xlabel('World Z (mm)', 'FontWeight', 'bold'); ylabel('World X (mm)', 'FontWeight', 'bold');
title('Top-Down (Z, X) Footprint & Y_{max} Contours (mm)', 'FontSize', 10.5, 'FontWeight', 'bold');
legend('Location', 'southwest', 'FontSize', 8);
sgtitle('Full 4-DOF 3D Reachable Workspace (mm)', 'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig8, fullfile(here, 'fig8_workspace_3d_FFA.png'), 'Resolution', 300);
savefig(fig8, fullfile(here, 'fig8_workspace_3d_FFA.fig'));

% --- Fig 9: 3D Workpiece Pick-Carry-Drop & 0-500 g Sweep (Color) ---
fig9 = figure('Name', 'Pick-Drop & Payload Sweep', 'Position', [130, 80, 1040, 460]);
subplot(1, 2, 1); hold on; grid on; box on;
yyaxis left
plot(t_grid, mag_y_mm, '--', 'Color', cBlue, 'LineWidth', 1.6, 'DisplayName', 'Magnet Tip Y_{mag} (mm)');
plot(t_grid, pf.y_mm,  '-',  'Color', cGreen, 'LineWidth', 2.2, 'DisplayName', '2-Part Piece Y_{piece} (mm)');
yline(params.y_ground_mm, '-.', 'Color', [0.35 0.38 0.42], 'LineWidth', 1.2, 'DisplayName', sprintf('Ground Plane (%.1f mm)', params.y_ground_mm));
ylabel('Vertical World Elevation Y (mm)', 'FontWeight', 'bold');
ylim([params.y_ground_mm - 12, max(mag_y_mm) * 1.18]); set(gca, 'YColor', 'k');
yyaxis right
plot(t_grid, pay.m_g, '-', 'Color', cAmber, 'LineWidth', 1.5, 'DisplayName', 'Switched Mass m(t) (g)');
ylabel('Electromagnet Carried Mass (g)', 'FontWeight', 'bold');
ylim([-10, max(125, params.payload_mass_nom_g * 1.40)]); set(gca, 'YColor', cAmber);
xline(t_pk, ':', 'Color', cGreen, 'LineWidth', 1.4, 'HandleVisibility', 'off');
xline(t_dr, ':', 'Color', cRed,   'LineWidth', 1.4, 'HandleVisibility', 'off');
xline(t_wps(8), ':', 'Color', cBlue, 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(t_pk - 0.25, params.payload_mass_nom_g * 0.45, sprintf('Pick @ %.2f s', t_pk), 'HorizontalAlignment', 'right', 'FontSize', 8, 'FontWeight', 'bold', 'Color', cGreen);
text(t_dr + 0.25, params.payload_mass_nom_g * 0.82, sprintf('Drop @ %.2f s', t_dr), 'HorizontalAlignment', 'left', 'FontSize', 8, 'FontWeight', 'bold', 'Color', cRed);
text(t_wps(8) - 0.25, params.payload_mass_nom_g * 0.55, sprintf('Home @ %.2f s', t_wps(8)), 'HorizontalAlignment', 'right', 'FontSize', 8, 'FontWeight', 'bold', 'Color', cBlue);
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold');
title(sprintf('2-Part Ground Pick-Drop & Return to Home (%.0f g)', params.payload_mass_nom_g), 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 7.1);

subplot(1, 2, 2); hold on; grid on; box on;
plot(m_sweep_g, swp_peak_Nmm(:, 1), '-^',  'Color', cGreen, 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'DisplayName', 'JGA25-370 DC Peak');
plot(m_sweep_g, swp_rms_Nmm(:, 1),  '--^', 'Color', cGreen*0.75, 'MarkerFaceColor', cGreen*0.75, 'LineWidth', 1.5, 'DisplayName', 'JGA25-370 DC RMS');
plot(m_sweep_g, swp_peak_Nmm(:, 3), '-o',  'Color', cBlue, 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'DisplayName', 'Rev5 Peak');
plot(m_sweep_g, swp_peak_Nmm(:, 4), '-s',  'Color', cRed,  'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'DisplayName', 'Rev7 Peak');
plot(m_sweep_g, swp_rms_Nmm(:, 3),  '--o', 'Color', [0.15 0.62 0.85], 'MarkerFaceColor', [0.15 0.62 0.85], 'LineWidth', 1.5, 'DisplayName', 'Rev5 RMS');
plot(m_sweep_g, swp_rms_Nmm(:, 4),  '--s', 'Color', cAmber, 'MarkerFaceColor', cAmber, 'LineWidth', 1.6, 'DisplayName', 'Rev7 RMS');
yline(dc_cont_Nmm, ':',  'Color', cGreen*0.7, 'LineWidth', 1.4, 'DisplayName', sprintf('JGA25-370 40%% Cont. (%.1f N\\cdotmm)', dc_cont_Nmm));
yline(cont_Nmm,    '-.', 'Color', cPurp, 'LineWidth', 1.5, 'DisplayName', sprintf('MG995 40%% Cont. (%.1f N\\cdotmm)', cont_Nmm));
yline(stall_Nmm,   ':',  'Color', cRed,  'LineWidth', 1.8, 'DisplayName', sprintf('MG995 Stall (%.1f N\\cdotmm)', stall_Nmm));
if ~isnan(m_max_cont_g)
    xline(m_max_cont_g, ':', 'Color', cPurp, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    plot(m_max_cont_g, cont_Nmm, 'p', 'Color', 'k', 'MarkerSize', 12, 'MarkerFaceColor', [0.98 0.82 0.12], 'DisplayName', sprintf('Max Cont. Payload = %.1f g', m_max_cont_g));
end
xlim([m_sweep_g(1), m_sweep_g(end)]);
xlabel('Payload Mass (g)', 'FontWeight', 'bold'); ylabel('Torque (N\cdotmm)', 'FontWeight', 'bold');
title(sprintf('0-500 g Payload Sweep (Max Continuous = %.1f g)', m_max_cont_g), 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 6.8, 'NumColumns', 2);
sgtitle('Electromagnet 3D Pick-Carry-Drop & Capacity Sweep', 'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig9, fullfile(here, 'fig9_payload_sweep_FFA.png'), 'Resolution', 300);
savefig(fig9, fullfile(here, 'fig9_payload_sweep_FFA.fig'));

% --- Fig 10: Motor Currents, 5V & 12V Rails, System Power & Cycle Energy ---
E_cycle_J   = pwr.energy_total_J(end);
E_5v_J      = pwr.energy_5v_J(end);
E_12v_J     = pwr.energy_12v_J(end);
E_cycle_mWh = E_cycle_J / 3.6;

fig10 = figure('Name', 'Power & Energy Analysis', 'Position', [100, 60, 1080, 720]);

subplot(2, 2, 1); hold on; grid on; box on;
plot(t_grid, pwr.i_dc_mot_A, '-',  'Color', cAmber, 'LineWidth', 1.6, 'DisplayName', 'JGA25-370 |I_a| (12V)');
plot(t_grid, pwr.i_srv0_A,   '-',  'Color', cGreen, 'LineWidth', 1.4, 'DisplayName', 'Turret MG995 I_0 (5V)');
plot(t_grid, pwr.i_srv5_A,   '-',  'Color', cBlue,  'LineWidth', 1.6, 'DisplayName', 'Shoulder MG995 I_5 (5V)');
plot(t_grid, pwr.i_srv7_A,   '-',  'Color', cRed,   'LineWidth', 1.6, 'DisplayName', 'Crank MG995 I_7 (5V)');
xline(t_pk, ':', 'Color', [0.3 0.6 0.3], 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(t_dr, ':', 'Color', [0.7 0.2 0.2], 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Current (A)', 'FontWeight', 'bold');
title('Individual Motor Current Draw (A)', 'FontSize', 10.5, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 7.5);

subplot(2, 2, 2); hold on; grid on; box on;
plot(t_grid, pwr.i_5v_rail_A, '-', 'Color', cBlue, 'LineWidth', 1.8, 'DisplayName', '5V Servo Rail I_{5V}(t)');
yline(mean(pwr.i_5v_rail_A), '--', 'Color', cGreen, 'LineWidth', 1.4, ...
    'DisplayName', sprintf('Mean = %.3f A', mean(pwr.i_5v_rail_A)));
yline(3 * params.mg995_stall_A_5v, ':', 'Color', cRed, 'LineWidth', 1.4, ...
    'DisplayName', sprintf('3x MG995 Stall (%.2f A)', 3 * params.mg995_stall_A_5v));
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Current (A)', 'FontWeight', 'bold');
title(sprintf('5V Rail (3x MG995 Servos): Peak = %.3f A, RMS = %.3f A', ...
    max(pwr.i_5v_rail_A), rms(pwr.i_5v_rail_A)), 'FontSize', 10, 'FontWeight', 'bold');
legend('Location', 'east', 'FontSize', 7.8);

subplot(2, 2, 3); hold on; grid on; box on;
plot(t_grid, pwr.i_12v_rail_A, '-',  'Color', cPurp,  'LineWidth', 1.8, 'DisplayName', '12V Supply Rail I_{12V}(t)');
plot(t_grid, pwr.i_dc_mot_A,   '--', 'Color', cAmber, 'LineWidth', 1.4, 'DisplayName', 'JGA25-370 Winding |I_a(t)|');
yline(params.dc_stall_current_A, ':', 'Color', cRed, 'LineWidth', 1.4, ...
    'DisplayName', sprintf('12V Stall (%.2f A)', params.dc_stall_current_A));
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold'); ylabel('Current (A)', 'FontWeight', 'bold');
title(sprintf('12V Rail (JGA25-370 DC): Peak = %.3f A, RMS = %.3f A, Mean = %.3f A', ...
    max(pwr.i_12v_rail_A), rms(pwr.i_12v_rail_A), mean(pwr.i_12v_rail_A)), 'FontSize', 9.6, 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 7.5);

subplot(2, 2, 4); hold on; grid on; box on;
yyaxis left
plot(t_grid, pwr.p_total_W, '-',  'Color', cBlue,  'LineWidth', 2.0, 'DisplayName', 'System Total P_{tot}(t)');
plot(t_grid, pwr.p_5v_W,    '--', 'Color', cGreen, 'LineWidth', 1.4, 'DisplayName', '5V Rail P_{5V}(t)');
plot(t_grid, pwr.p_12v_W,   '-.', 'Color', cPurp,  'LineWidth', 1.4, 'DisplayName', '12V Rail P_{12V}(t)');
ylabel('Power (W)', 'FontWeight', 'bold');
ylim([0, max(pwr.p_total_W) * 1.25]); set(gca, 'YColor', cBlue);
yyaxis right
plot(t_grid, pwr.energy_total_J, '-', 'Color', cRed, 'LineWidth', 2.0, 'DisplayName', 'Cumulative Energy E(t)');
plot(t_grid(end), E_cycle_J, 'p', 'Color', 'k', 'MarkerSize', 12, 'MarkerFaceColor', [0.98 0.82 0.12], ...
    'DisplayName', sprintf('E_{cycle} = %.2f J (%.2f mWh)', E_cycle_J, E_cycle_mWh));
ylabel('Cumulative Energy (J)', 'FontWeight', 'bold');
ylim([0, E_cycle_J * 1.18]); set(gca, 'YColor', cRed);
xlim([0, t_grid(end)]);
xlabel('Time (s)', 'FontWeight', 'bold');
title(sprintf('System Power (Pk=%.2f W, Avg=%.2f W) & Cycle Energy (%.2f J)', ...
    max(pwr.p_total_W), mean(pwr.p_total_W), E_cycle_J), 'FontSize', 9.6, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 7.2);

sgtitle(sprintf('Dual-Rail (5V / 12V) Current, Power Draw & Cycle Energy (T_{cycle} = %.2f s)', params.T_total), ...
    'FontSize', 12.5, 'FontWeight', 'bold');
exportgraphics(fig10, fullfile(here, 'fig10_power_and_energy_FFA.png'), 'Resolution', 300);
savefig(fig10, fullfile(here, 'fig10_power_and_energy_FFA.fig'));

%% 8. Print Verification & Sizing Summary
fprintf('[8/8] Verification Summary & Actuator Sizing Table:\n\n');

pass_kin = (max_track_err_mm < 0.5) && (max_track_errT_mm < 0.5) && (max_tilt_deg < 0.01) && (max_jac_err < 1e-6) && (max_carry_slip_mm < 0.5) && (home_ret_err_mm < 0.5);
pass_dyn = (rel_err_dc_pct < 5.0) && (rel_err5_pct < 5.0) && (rel_err7_pct < 5.0);
pass_dc  = (peak_dc_kgfmm < params.dc_stall_kgfmm_12v) && (rms_dc_kgfmm < params.dc_cont_ratio * params.dc_stall_kgfmm_12v);
pass_srv = all(peaks_kgfmm < params.mg995_stall_kgfmm_4v8) && all(rms_kgfmm < params.mg995_cont_ratio * params.mg995_stall_kgfmm_4v8);

fprintf('--- KINEMATICS, JACOBIAN & 3D WORKPIECE VALIDATION ---\n');
fprintf('  Max IK/FK Round-Trip Error  : %.3e mm   [PASS]\n', max_ik_rt_mm);
fprintf('  Max Jacobian FD Error       : %.3e      [PASS]\n', max_jac_err);
fprintf('  Joint-Space Track Max / RMS : %.4f / %.4f mm (Plunge Bow %.3f mm) [%s]\n', ...
    max_track_err_mm, rms_track_err_mm, bow_J_mm, pass_str(max_track_err_mm < 0.5));
fprintf('  Task-Space  Track Max       : %.4f mm          (Plunge Bow %.3f mm) [%s]\n', ...
    max_track_errT_mm, bow_T_mm, pass_str(max_track_errT_mm < 0.5));
fprintf('  3D Piece Carry Slip / Retract / Home : %.4f mm / %.2f mm / %.4f mm [%s]\n', ...
    max_carry_slip_mm, retract_clear_mm, home_ret_err_mm, pass_str((max_carry_slip_mm < 0.5) && (home_ret_err_mm < 0.5)));
fprintf('  Max EE Tilt Deviation       : %.4f deg         (Target < 0.01 deg)  [%s]\n', max_tilt_deg, pass_str(max_tilt_deg < 0.01));
fprintf('  3D Safe Reachable Volume    : %.3e mm^3\n\n', vol_3d_mm3);

fprintf('--- EULER-LAGRANGE DYNAMICS (ZERO DAMPING, %.0f g SWITCHED PAYLOAD) ---\n', params.payload_mass_nom_g);
fprintf('  JGA25-370 DC Peak / RMS / St: %.2f%% / %.2f%% / %.2f%%  (Target < 5%%) [%s]\n', rel_err_dc_pct, rms_err_dc_pct, stat_err_dc_pct, pass_str(rel_err_dc_pct < 5.0));
fprintf('  Revolute5    Peak / RMS / St: %.2f%% / %.2f%% / %.2f%%  (Target < 5%%) [%s]\n', rel_err5_pct, rms_err5_pct, stat_err5_pct, pass_str(rel_err5_pct < 5.0));
fprintf('  Revolute7    Peak / RMS / St: %.2f%% / %.2f%% / %.2f%%  (Target < 5%%) [%s]\n\n', rel_err7_pct, rms_err7_pct, stat_err7_pct, pass_str(rel_err7_pct < 5.0));

fprintf('--- 4-ACTUATOR SIZING SUMMARY (DAMPED, %.0f g SWITCHED PAYLOAD, PID=%d) ---\n', ...
    params.payload_mass_nom_g, params.use_rail_pid_default);
fprintf('  %-24s | %-11s | %-11s | %-12s | %-12s | %-16s\n', ...
    'Actuator (Joint)', 'Peak (Nmm)', 'RMS (Nmm)', 'Peak kgf*mm', 'RMS kgf*mm', 'Sizing (Pk/Cont)');
fprintf('  %s\n', repmat('-', 1, 98));
dc_pct_stall = 100.0 * peak_dc_kgfmm / params.dc_stall_kgfmm_12v;
dc_pct_cont  = 100.0 * rms_dc_kgfmm  / (params.dc_cont_ratio * params.dc_stall_kgfmm_12v);
dc_status = sprintf('%s (%.0f%%/%.0f%%)', pass_str(pass_dc), dc_pct_stall, dc_pct_cont);
fprintf('  %-24s | %7.2f Nmm | %7.2f Nmm | %11.2f | %11.2f | %-16s\n', ...
    'JGA25-370 Rail (16T GT2)', peak_dc_Nmm, rms_dc_Nmm, peak_dc_kgfmm, rms_dc_kgfmm, dc_status);
srvNames = {'Turret Yaw (Revolute)', 'Shoulder (Revolute5)', 'Rear Crank (Revolute7)'};
for k = 1:3
    pct_stall = 100.0 * peaks_kgfmm(k) / params.mg995_stall_kgfmm_4v8;
    pct_cont  = 100.0 * rms_kgfmm(k)   / (params.mg995_cont_ratio * params.mg995_stall_kgfmm_4v8);
    status_s = sprintf('PASS (%.0f%%/%.0f%%)', pct_stall, pct_cont);
    if peaks_kgfmm(k) >= params.mg995_stall_kgfmm_4v8 || rms_kgfmm(k) >= params.mg995_cont_ratio * params.mg995_stall_kgfmm_4v8
        status_s = 'CHECK';
    end
    fprintf('  %-24s | %7.2f Nmm | %7.2f Nmm | %11.2f | %11.2f | %-16s\n', ...
        srvNames{k}, peaks_Nmm(k), rms_Nmm(k), peaks_kgfmm(k), rms_kgfmm(k), status_s);
end
fprintf('  JGA25-370 Telemetry      : Peak Speed = %.1f / %.0f RPM | Peak/RMS Current = %.3f / %.3f A | Vmax = %.2f V | Rail F_pk/rms = %.2f/%.2f N\n', ...
    peak_dc_rpm, params.dc_noload_rpm, peak_dc_A, rms_dc_A, peak_dc_V, peak_N, rms_N);
fprintf('  JGA25-370 PID ON vs OFF  : PID ON Peak/RMS = %.2f / %.2f Nmm | PID OFF Peak/RMS = %.2f / %.2f Nmm\n', ...
    peak_dc_Nmm, rms_dc_Nmm, peak_dc_nopid_Nmm, rms_dc_nopid_Nmm);
fprintf('\n  Payload Sweep (0-500 g) Max Continuous Capacity : %.1f g (MG995 limit; JGA25-370 stays < %.1f N*mm up to 500 g)\n', ...
    m_max_cont_g, dc_cont_Nmm);

fprintf('\n--- ELECTRICAL CURRENT, POWER & CYCLE ENERGY SUMMARY (T_cycle = %.2f s) ---\n', params.T_total);
fprintf('  JGA25-370 Motor |I_a|    : Peak = %.3f A | RMS = %.3f A | Mean = %.3f A\n', ...
    max(pwr.i_dc_mot_A), rms(pwr.i_dc_mot_A), mean(pwr.i_dc_mot_A));
fprintf('  Turret MG995 (5V)        : Peak = %.3f A | RMS = %.3f A | Mean = %.3f A\n', ...
    max(pwr.i_srv0_A), rms(pwr.i_srv0_A), mean(pwr.i_srv0_A));
fprintf('  Shoulder MG995 (5V)      : Peak = %.3f A | RMS = %.3f A | Mean = %.3f A\n', ...
    max(pwr.i_srv5_A), rms(pwr.i_srv5_A), mean(pwr.i_srv5_A));
fprintf('  Crank MG995 (5V)         : Peak = %.3f A | RMS = %.3f A | Mean = %.3f A\n', ...
    max(pwr.i_srv7_A), rms(pwr.i_srv7_A), mean(pwr.i_srv7_A));
fprintf('  5V Servo Rail Total      : Peak = %.3f A | RMS = %.3f A | Mean = %.3f A | P_pk/avg = %.2f/%.2f W | E_5V = %.2f J\n', ...
    max(pwr.i_5v_rail_A), rms(pwr.i_5v_rail_A), mean(pwr.i_5v_rail_A), max(pwr.p_5v_W), mean(pwr.p_5v_W), E_5v_J);
fprintf('  12V DC Motor Rail Total  : Peak = %.3f A | RMS = %.3f A | Mean = %.3f A | P_pk/avg = %.2f/%.2f W | E_12V = %.2f J\n', ...
    max(pwr.i_12v_rail_A), rms(pwr.i_12v_rail_A), mean(pwr.i_12v_rail_A), max(pwr.p_12v_W), mean(pwr.p_12v_W), E_12v_J);
fprintf('  WHOLE SYSTEM POWER/ENERGY: Peak = %.2f W | Mean = %.2f W | Cycle Energy = %.2f J (%.3f mWh) | Cycle Time = %.2f s\n', ...
    max(pwr.p_total_W), mean(pwr.p_total_W), E_cycle_J, E_cycle_mWh, params.T_total);
fprintf('  OVERALL SUITE STATUS: %s\n', pass_str(pass_kin && pass_dyn && pass_srv && pass_dc));
fprintf('========================================================================\n');

%% Helper Functions
function s = pass_str(tf)
if tf, s = 'PASS'; else, s = 'FAIL'; end
end

function [q_sim, dq_sim, ddq_sim, ee, eff, traj, pay, pf, dc, pwr] = extract_signals(simOut, t_grid, params, interp_mode)
ee_ts  = simOut.ee_pose;
js_ts  = simOut.joint_states;
je_ts  = simOut.joint_efforts;
tc_ts  = simOut.traj_cmd_log;
ps_ts  = simOut.payload_state;
pf_ts  = simOut.piece_pose;

ee.x_mm       = interp_ts(ee_ts.x_mm, t_grid);
ee.y_mm       = interp_ts(ee_ts.y_mm, t_grid);
ee.z_mm       = interp_ts(ee_ts.z_mm, t_grid);
ee.q_tilt_deg = interp_ts(ee_ts.q_tilt_deg, t_grid);

q_sim = [ ...
    interp_ts(js_ts.z_rail_mm, t_grid), ...
    interp_ts(js_ts.q0_deg,    t_grid), ...
    interp_ts(js_ts.q5_deg,    t_grid), ...
    interp_ts(js_ts.q7_deg,    t_grid)];
dq_sim = [ ...
    interp_ts(js_ts.v_rail_mms, t_grid), ...
    interp_ts(js_ts.w0_degs,    t_grid), ...
    interp_ts(js_ts.w5_degs,    t_grid), ...
    interp_ts(js_ts.w7_degs,    t_grid)];

traj.X_mm      = interp_ts(tc_ts.X_mm, t_grid);
traj.Y_mm      = interp_ts(tc_ts.Y_mm, t_grid);
traj.Z_mm      = interp_ts(tc_ts.Z_mm, t_grid);
traj.z_rail_mm = interp_ts(tc_ts.z_rail_mm, t_grid);

N = numel(t_grid);
traj.q_cmd = zeros(N, 4); traj.dq_cmd = zeros(N, 4); traj.ddq_cmd = zeros(N, 4);
for i = 1:N
    [~, ~, ~, ~, qc, dqc, ddqc] = plan_trajectory_FFA(t_grid(i), params.waypoints_xyz, params.seg_durations, params.t_start_hold, interp_mode, params);
    traj.q_cmd(i, :)   = [qc(1),  params.s0*qc(2),  params.s5*(qc(3) - 90.0),  params.s7*(qc(4) - 90.0)];
    traj.dq_cmd(i, :)  = [dqc(1), params.s0*dqc(2), params.s5*dqc(3),           params.s7*dqc(4)];
    traj.ddq_cmd(i, :) = [ddqc(1),params.s0*ddqc(2),params.s5*ddqc(3),          params.s7*ddqc(4)];
end
ddq_sim = traj.ddq_cmd;

eff.f_rail_N = interp_ts(je_ts.f_rail_N, t_grid);
eff.t0_Nmm   = interp_ts(je_ts.t0_Nmm,   t_grid);
eff.t5_Nmm   = interp_ts(je_ts.t5_Nmm,   t_grid);
eff.t7_Nmm   = interp_ts(je_ts.t7_Nmm,   t_grid);

pay.m_g = interp_ts(ps_ts.m_payload_g, t_grid);
pay.on  = interp_ts(ps_ts.magnet_on,   t_grid);

pf.x_mm = interp_ts(pf_ts.px_mm, t_grid);
pf.y_mm = interp_ts(pf_ts.py_mm, t_grid);
pf.z_mm = interp_ts(pf_ts.pz_mm, t_grid);

dc_ts = simOut.dc_motor_state;
dc.t_dc_Nmm        = interp_ts(dc_ts.t_dc_Nmm,        t_grid);
dc.t_dc_pulley_Nmm = interp_ts(dc_ts.t_dc_pulley_Nmm, t_grid);
dc.rpm_dc          = interp_ts(dc_ts.rpm_dc,          t_grid);
dc.i_dc_A          = interp_ts(dc_ts.i_dc_A,          t_grid);
dc.v_dc_V          = interp_ts(dc_ts.v_dc_V,          t_grid);
dc.enc_counts      = interp_ts(dc_ts.enc_counts,      t_grid);
dc.pwm_cmd         = interp_ts(dc_ts.pwm_cmd,         t_grid);
dc.holding_flag    = interp_ts(dc_ts.holding_flag,    t_grid);
dc.fault_flag      = interp_ts(dc_ts.fault_flag,      t_grid);

pw_ts = simOut.power_state;
pwr.i_dc_mot_A     = interp_ts(pw_ts.i_dc_mot_A,     t_grid);
pwr.i_srv0_A       = interp_ts(pw_ts.i_srv0_A,       t_grid);
pwr.i_srv5_A       = interp_ts(pw_ts.i_srv5_A,       t_grid);
pwr.i_srv7_A       = interp_ts(pw_ts.i_srv7_A,       t_grid);
pwr.i_5v_rail_A    = interp_ts(pw_ts.i_5v_rail_A,    t_grid);
pwr.i_12v_rail_A   = interp_ts(pw_ts.i_12v_rail_A,   t_grid);
pwr.p_5v_W         = interp_ts(pw_ts.p_5v_W,         t_grid);
pwr.p_12v_W        = interp_ts(pw_ts.p_12v_W,        t_grid);
pwr.p_total_W      = interp_ts(pw_ts.p_total_W,      t_grid);
pwr.energy_5v_J    = interp_ts(pw_ts.energy_5v_J,    t_grid);
pwr.energy_12v_J   = interp_ts(pw_ts.energy_12v_J,   t_grid);
pwr.energy_total_J = interp_ts(pw_ts.energy_total_J, t_grid);
end

function y = interp_ts(tsObj, t_grid)
[tu, iu] = unique(tsObj.Time, 'stable');
du = squeeze(tsObj.Data);
if isrow(du) && numel(tu) > 1
    du = du.';
end
du = du(iu);
y = interp1(tu, double(du), t_grid, 'pchip', 'extrap');
end
