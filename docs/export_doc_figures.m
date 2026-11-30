function export_doc_figures()
% EXPORT_DOC_FIGURES Exports high-DPI Simulink screenshots and color schematic
%   Saves all documentation assets under docs/figs/ for print-ready clarity.

here = fileparts(mfilename('fullpath'));
projDir = fileparts(here);
figDir = fullfile(here, 'figs');
if ~exist(figDir, 'dir')
    mkdir(figDir);
end

cd(projDir);
FA4_DataFile; %#ok<NASGU>
params = params_FFA();
if ~exist(fullfile(projDir, 'FFA.slx'), 'file')
    build_FFA();
end

%% 1. Copy the 10 color analysis plots into docs/figs/
plotNames = { ...
    'fig1_workspace_FFA.png', ...
    'fig2_kinematics_validation_FFA.png', ...
    'fig3_trajectory_profiles_FFA.png', ...
    'fig4_dynamics_validation_FFA.png', ...
    'fig5_actuator_sizing_FFA.png', ...
    'fig6_manipulability_FFA.png', ...
    'fig7_task_vs_joint_space_FFA.png', ...
    'fig8_workspace_3d_FFA.png', ...
    'fig9_payload_sweep_FFA.png', ...
    'fig10_power_and_energy_FFA.png'};
for k = 1:numel(plotNames)
    src = fullfile(projDir, plotNames{k});
    dst = fullfile(figDir, plotNames{k});
    if exist(src, 'file')
        copyfile(src, dst, 'f');
    end
end

%% 2. Export high-DPI auto-cropped Simulink screenshots (do NOT modify or save FFA.slx)
mdl = 'FFA';
if ~bdIsLoaded(mdl)
    load_system(mdl);
end
if ~isempty(find_system(mdl, 'SearchDepth', 1, 'Name', 'Use_Grid_Coords'))
    if eval(get_param([mdl '/Use_Grid_Coords'], 'Value')) ~= 0
        pkG = eval(get_param([mdl '/Pick_Grid_Coord'],  'Value'));
        plG = eval(get_param([mdl '/Place_Grid_Coord'], 'Value'));
        tH  = eval(get_param([mdl '/Start_Hold_s'],     'Value'));
        [params.waypoints_xyz, params.pick_cell_center_mm, params.place_cell_center_mm, ...
         params.seg_durations, params.pick_drop_times_s, params.T_total] = grid_to_waypoints_FFA(pkG, plG, params, tH);
    end
end

shots = { ...
    'FFA',                     'simulink_top_level.png'; ...
    'FFA/Trajectory_Planner',  'simulink_planner.png'; ...
    'FFA/IK_and_Limit_Guard',  'simulink_ik_guard.png'; ...
    'FFA/FFA_Plant',           'simulink_plant.png'; ...
    'FFA/Logging_and_Scopes',  'simulink_logging.png'};

% Run once so top-level Cycle_Energy_J, Cycle_Time_s, and Logging Display blocks show live values
simOut = sim(mdl); %#ok<NASGU>

for k = 1:size(shots, 1)
    sys = shots{k, 1};
    outPng = fullfile(figDir, shots{k, 2});
    print(['-s' sys], '-dpng', '-r400', outPng);
    crop_white_margin(outPng, 25);
end
close_system(mdl, 0);

%% 3. Generate Rich-Color 3D Posture & 2D Parallelogram Loop Architecture Schematic
figM = figure('Name', 'Mechanism Architecture', 'Position', [60, 60, 1280, 560], 'Color', 'w');

% --- Left Panel: 3D Rail + Multi-Pose Arm & Trajectory Path ---
subplot(1, 2, 1); hold on; grid on; box on;
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');

% 2040 Rail along +Z + Dual 8x12 (40x40 mm) Ground Grids at Y = params.y_ground_mm
yg = params.y_ground_mm; dg = params.grid_cell_mm;
zg = params.grid_z_min_mm + (0:params.grid_nz)*dg;
xLg = params.rail_x_span_mm(1) - (0:params.grid_nx)*dg;
xRg = params.rail_x_span_mm(2) + (0:params.grid_nx)*dg;
for jz = 1:numel(zg)
    plot3([zg(jz) zg(jz)], [xLg(end) xLg(1)], [yg yg], '-', 'Color', [0.78 0.80 0.84], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    plot3([zg(jz) zg(jz)], [xRg(1) xRg(end)], [yg yg], '-', 'Color', [0.78 0.80 0.84], 'LineWidth', 0.6, 'HandleVisibility', 'off');
end
for ix = 1:numel(xLg)
    plot3([zg(1) zg(end)], [xLg(ix) xLg(ix)], [yg yg], '-', 'Color', [0.78 0.80 0.84], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    plot3([zg(1) zg(end)], [xRg(ix) xRg(ix)], [yg yg], '-', 'Color', [0.78 0.80 0.84], 'LineWidth', 0.6, 'HandleVisibility', 'off');
end
pkc = params.pick_cell_center_mm; plc = params.place_cell_center_mm;
patch([pkc(3)-20 pkc(3)+20 pkc(3)+20 pkc(3)-20], [pkc(1)-20 pkc(1)-20 pkc(1)+20 pkc(1)+20], [yg yg yg yg], ...
    params.piece_pastel_rgb, 'EdgeColor', [0.05 0.58 0.30], 'LineWidth', 1.2, 'DisplayName', 'Pick / Place Ground Cells');
patch([plc(3)-20 plc(3)+20 plc(3)+20 plc(3)-20], [plc(1)-20 plc(1)-20 plc(1)+20 plc(1)+20], [yg yg yg yg], ...
    params.piece_pastel_rgb, 'EdgeColor', [0.05 0.58 0.30], 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot3(params.rail_z_span_mm, [params.x_turret, params.x_turret], [yg+20, yg+20], ...
    'Color', [0.25 0.28 0.35], 'LineWidth', 5.0, 'DisplayName', '2040 Linear Rail (1000 mm)');

% Trajectory curve in 3D Cartesian space (mm)
n_wp = size(params.waypoints_xyz, 1);
wp_q = zeros(n_wp, 4);
for i = 1:n_wp
    [zr, th0, th1, a2] = IK(params.waypoints_xyz(i,1), params.waypoints_xyz(i,2), params.waypoints_xyz(i,3), params.waypoints_xyz(i,4), params);
    wp_q(i, :) = [zr, th0, th1, a2];
end
t_vec = (0:0.02:params.T_total)';
q_vec = quintic_traj(t_vec, wp_q, params.seg_durations, params.t_start_hold);
[X_p, Y_p, Z_p] = FK(q_vec(:,1), q_vec(:,2), q_vec(:,3), q_vec(:,4), params);
plot3(Z_p, X_p, Y_p, '-', 'Color', [0.00 0.45 0.74], 'LineWidth', 1.8, 'DisplayName', 'End-Effector Path');
plot3(params.waypoints_xyz(:,3), params.waypoints_xyz(:,1), params.waypoints_xyz(:,2), ...
    'o', 'Color', [0.85 0.15 0.15], 'MarkerSize', 6, 'MarkerFaceColor', [0.98 0.80 0.20], ...
    'LineWidth', 1.4, 'DisplayName', 'Waypoints 1-8');

% Draw kinematic skeleton at Key Poses: 1 (Home), 3 (Pick), 6 (Place/Drop)
poseIdx = [1, 3, 6];
poseColors = {[0.45 0.45 0.55], [0.00 0.55 0.35], [0.75 0.15 0.15]};
for idx = 1:numel(poseIdx)
    wi = poseIdx(idx);
    zr  = wp_q(wi, 1); th0 = wp_q(wi, 2); th1 = wp_q(wi, 3); a2 = wp_q(wi, 4);
    p_base = [params.z_turret0 + zr, params.x_turret, 0];
    p_sh   = [params.z_turret0 + zr + params.d_lat*sind(th0), ...
              params.x_turret + params.d_lat*cosd(th0), params.y_shoulder];
    r_elb  = params.l1 * cosd(th1);
    p_elb  = [params.z_turret0 + zr + params.d_lat*sind(th0) + r_elb*cosd(th0), ...
              params.x_turret + params.d_lat*cosd(th0) - r_elb*sind(th0), ...
              params.y_shoulder + params.l1*sind(th1)];
    r_wr   = r_elb + params.l2 * cosd(a2);
    p_wr   = [params.z_turret0 + zr + params.d_lat*sind(th0) + r_wr*cosd(th0), ...
              params.x_turret + params.d_lat*cosd(th0) - r_wr*sind(th0), ...
              params.y_shoulder + params.l1*sind(th1) + params.l2*sind(a2)];
    p_ee   = [params.waypoints_xyz(wi, 3), params.waypoints_xyz(wi, 1), params.waypoints_xyz(wi, 2)];
    pts = [p_base; p_sh; p_elb; p_wr; p_ee];
    plot3(pts(:,1), pts(:,2), pts(:,3), '-', 'Color', poseColors{idx}, ...
        'LineWidth', 2.0, 'Marker', 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
        'HandleVisibility', 'off');
    if wi == 1, lbl = 'WP1,8'; else, lbl = sprintf('WP%d', wi); end
    text(p_ee(1)+12, p_ee(2), p_ee(3)+14, lbl, 'FontSize', 8.5, 'FontWeight', 'bold', 'Color', poseColors{idx});
end
xlabel('World Z (Rail, mm)', 'FontSize', 9.5, 'FontWeight', 'bold');
ylabel('World X (mm)', 'FontSize', 9.5, 'FontWeight', 'bold');
zlabel('World Y (Vertical Up, mm)', 'FontSize', 9.5, 'FontWeight', 'bold');
title('3D Kinematic Postures & Trajectory (mm)', 'FontSize', 10.5, 'FontWeight', 'bold');
view(38, 22);
axis tight; xlim([-30, 1010]); ylim([-340, 355]); zlim([yg - 12, 300]);
legend('Location', 'northeast', 'FontSize', 7.0);

% --- Right Panel: 2D Closed-Loop Parallelogram Schematic (Home Pose) ---
subplot(1, 2, 2); hold on; grid on; box on;
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
th1 = params.th1_home; a2 = params.a2_home;
O  = [0, 0];
E  = params.l1 * [cosd(th1), sind(th1)];
C  = -params.r_crank * [cosd(a2), sind(a2)];
B  = E - params.r_crank * [cosd(a2), sind(a2)];
W  = E + params.l2 * [cosd(a2), sind(a2)];
P0 = params.lv_pivot;
PE = E + params.lv_pivot;
PW = PE + (W - E);
EE = W + [params.r_ee, 0];

% Main driven arms (royal blue), Loop 1 rear rod (crimson), Loops 2-3 leveling (emerald)
plot([O(1) E(1)], [O(2) E(2)], '-', 'Color', [0.00 0.38 0.72], 'LineWidth', 3.0);
plot([B(1) W(1)], [B(2) W(2)], '-', 'Color', [0.00 0.38 0.72], 'LineWidth', 3.0);
plot([O(1) C(1)], [O(2) C(2)], '-', 'Color', [0.80 0.15 0.15], 'LineWidth', 2.4);
plot([C(1) B(1)], [C(2) B(2)], '--', 'Color', [0.80 0.15 0.15], 'LineWidth', 1.8);
plot([P0(1) PE(1)], [P0(2) PE(2)], '-', 'Color', [0.05 0.58 0.32], 'LineWidth', 2.2);
plot([O(1) P0(1)],  [O(2) P0(2)],  ':', 'Color', [0.05 0.58 0.32], 'LineWidth', 1.6);
plot([E(1) PE(1)],  [E(2) PE(2)],  ':', 'Color', [0.05 0.58 0.32], 'LineWidth', 1.6);
plot([PE(1) PW(1)], [PE(2) PW(2)], '-', 'Color', [0.05 0.58 0.32], 'LineWidth', 1.8);
plot([W(1) PW(1)],  [W(2) PW(2)],  '-', 'Color', [0.20 0.20 0.25], 'LineWidth', 2.0);
plot([W(1) EE(1)],  [W(2) EE(2)],  'k-', 'LineWidth', 2.5);
plot([EE(1) EE(1)], [EE(2) EE(2)-39], '-', 'Color', [0.85 0.55 0.05], 'LineWidth', 2.6);

plot([O(1)-65, O(1)+190], [O(2), O(2)], 'k:', 'LineWidth', 0.8);
plot([O(1), O(1)], [O(2)-50, O(2)+165], 'k:', 'LineWidth', 0.8);
joints2d = [O; E; C; B; W; P0; PE; PW; EE];
plot(joints2d(:,1), joints2d(:,2), 'ko', 'MarkerSize', 5.5, 'MarkerFaceColor', 'w', 'LineWidth', 1.3);

text(O(1)+5,   O(2)-10, 'Shoulder (Rev5) / Crank (Rev7)', 'FontSize', 7.8, 'FontWeight', 'bold', 'Color', [0.00 0.30 0.60]);
text(E(1)-58,  E(2)-12, 'Elbow (Rev2)', 'FontSize', 7.8);
text(C(1)-56,  C(2)-14, 'r_c = 54 mm', 'FontSize', 7.5, 'Color', [0.75 0.12 0.12]);
text(0.45*E(1)+6, 0.45*E(2)-8, 'l_1 = 148 mm (Loop 1 & 2)', 'FontSize', 7.8, 'FontWeight', 'bold', 'Color', [0.00 0.30 0.60]);
text(0.5*(E(1)+W(1))+6, 0.5*(E(2)+W(2))+12, 'l_2 = 160 mm (Loop 3)', 'FontSize', 7.8, 'FontWeight', 'bold', 'Color', [0.00 0.30 0.60]);
text(EE(1)+4,  EE(2)-20, 'EE + Magnet (d\phi_{ee}/dt = 0)', 'FontSize', 7.8, 'FontWeight', 'bold', 'Color', [0.65 0.40 0.00]);
text(P0(1)-62, P0(2)+16, 'Level Bar 1 (148 mm)', 'FontSize', 7.5, 'Color', [0.05 0.50 0.28]);

xlabel('Planar Forward Axis r - r_{ee} (mm)', 'FontSize', 9.5, 'FontWeight', 'bold');
ylabel('Vertical Axis Y - y_{shoulder} (mm)', 'FontSize', 9.5, 'FontWeight', 'bold');
title('2D Closed-Loop Planar Linkage (Home Pose, mm)', 'FontSize', 10.5, 'FontWeight', 'bold');
axis equal; xlim([-110, 235]); ylim([-65, 195]);

sgtitle('Mechanical Architecture & 3-Loop Parallelogram Geometry', 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(figM, fullfile(figDir, 'fig_mech_architecture.png'), 'Resolution', 350);
close(figM);
fprintf('Exported color Simulink screenshots and mechanism schematic to %s\n', figDir);
end

function crop_white_margin(pngPath, padPx)
img = imread(pngPath);
if ndims(img) < 3, return; end
mask = any(img < 252, 3);
rows = find(any(mask, 2));
cols = find(any(mask, 1));
if isempty(rows) || isempty(cols), return; end
[H, W, ~] = size(img);
r0 = max(1, rows(1) - padPx); r1 = min(H, rows(end) + padPx);
c0 = max(1, cols(1) - padPx); c1 = min(W, cols(end) + padPx);
imwrite(img(r0:r1, c0:c1, :), pngPath);
end
