function out = params_FFA()
% PARAMS_FFA Single source of truth for FFA (Final Full Assembly) 4-DOF arm.
%   p = params_FFA() returns the parameter struct (Simulink codegen-safe).
%   params_FFA() with no output arguments assigns `params` in caller workspace.

%% Local constants (keeps struct `p` strictly write-only during construction)
q5_home       = -2.1951064810535783;
q7_home       = -119.18193824256788;
th1_home      = q5_home + 90.0;
a2_home       = q7_home + 90.0;

t_start_hold  = 0.5;
seg_durations = [2.55, 1.40, 1.40, 4.20, 1.35, 1.35, 6.75];
t_end_hold    = 0.5;
T_total       = t_start_hold + sum(seg_durations) + t_end_hold;

bodies = struct( ...
    'm0',  0.111243068, ...
    'm1',  0.347345559, 'c1_xz', [0.51216576, 4.20703274], ...
    'm_arm_unloaded', 0.253103261, ...
    'm23', 0.046232100000000, 'c23', [ 68.09850, -2.04413], 'I23', 117.468345, ...
    'm20', 0.018776780000000, 'c20', [-22.62270,  0.00000], 'I20',  11.0630425, ...
    'm21', 0.009806120000000, 'c21', [ 86.19557,  0.00000], 'I21',  26.4121861, ...
    'm22', 0.043844530000000, 'c22', [ 56.70011,  4.74838], 'I22', 163.541605, ...
    'm24', 0.011006070000000, 'c24', [ 74.00000,  4.99051], 'I24',  34.0565872, ...
    'm25', 0.007995220000000, 'c25', [  0.00000, 15.72478], 'I25',   4.83090854, ...
    'm26', 0.011619030000000, 'c26', [ 83.18001,  0.00000], 'I26',  41.5060315, ...
    'm27', 0.117202560000000, 'c27', [ 29.61382, -18.50340], 'I27',  31.7706302, ...
    'm27_unloaded', 0.103822951567, 'c27_unloaded', [29.544722769169, -16.378339356240], 'I27_unloaded', 31.2605766, ...
    'x_lat', [2.49964854, -4.90815299, 2.41018923, 2.40000000, 28.80394181, 23.08448715, 28.78186655, 2.39999997, 2.40000000]);

%% Construct Parameter Struct (never read `p` fields before construction finishes)
p = struct();

% World & Gravity (mm/s^2)
p.g       = 9806.65;
p.gravity = [0, -9806.65, 0];

% Link Lengths & Mechanism Offsets (mm)
p.l1              = 148.0;
p.l2              = 160.0;
p.r_crank         = 54.0;
p.x_turret        = 7.132084443179538;
p.y_turret        = 35.15324375036711;
p.z_turret0       = 47.54359580380343;
p.y_shoulder      = 91.92008348922436;
p.r_ee            = 20.72763396687970;
p.y_ee            = 0.0;
p.d_lat           = 5.40000000000000;
p.r_magnet_offset = 29.764;
p.y_magnet_offset = -38.998;
p.lv_pivot        = [-34.404385860138, 24.090210326744];

% CAD Home Angles & Sign Conventions (mm, deg)
p.z_rail_home = 0.0;
p.q0_home     = 0.0;
p.q5_home     = q5_home;
p.q7_home     = q7_home;
p.s0          = 1.0;
p.s5          = 1.0;
p.s7          = 1.0;
p.th1_home    = th1_home;
p.a2_home     = a2_home;
p.X_home      = 12.532084443180;
p.Y_home      = 161.797966978449;
p.Z_home      = 213.632125803803;

% Standalone & Coupled Collision/Singularity Limits (mm, deg)
p.z_rail_min = 0.0;
p.z_rail_max = 890.0;
p.q0_min     = -90.0;
p.q0_max     =  90.0;
p.q5_sw_min  = -65.0;
p.q5_sw_max  =  73.0;
p.q5_min     = -65.0;
p.q5_max     =  35.0;
p.q7_min     = -213.0;
p.q7_max     = -107.0;
p.sep_min    =  35.0;
p.sep_max    = 150.0;

% Converter & Damping Parameters (s, N/(mm/s), N*mm/(rad/s))
p.filter_tau = 0.0003;
p.b_rail     = 0.015;
p.b_servo    = 50.0;

% MG995 Servo Benchmarks (kgf*mm, N*mm, 5V Rail Electrical)
p.mg995_stall_kgfmm_4v8 = 94.0;
p.mg995_stall_Nmm_4v8   = 94.0 * 9.80665;
p.mg995_stall_kgfmm_6v0 = 110.0;
p.mg995_cont_ratio      = 0.40;
p.Nmm_to_kgfmm          = 1.0 / 9.80665;
p.v_rail_5v             = 5.0;
p.v_rail_12v            = 12.0;
p.mg995_idle_A          = 0.010;
p.mg995_noload_run_A    = 0.170;
p.mg995_stall_A_5v      = 1.20;
p.mg995_noload_degs     = 300.0;

% JGA25-370 (12V, 250 RPM) DC Gearmotor + 16T GT2 Belt Drive + Hall Encoder
p.gt2_teeth             = 16;
p.gt2_pitch_mm          = 2.0;
p.pulley_circ_mm        = 32.0;
p.r_pulley_mm           = 32.0 / (2.0 * pi);
p.dc_belt_eff           = 0.95;
p.rail_counts_per_cm    = 117.9;
p.rail_counts_per_mm    = 11.79;
p.dc_v_rated_V          = 12.0;
p.dc_noload_rpm         = 250.0;
p.dc_noload_rads        = 250.0 * (2.0 * pi / 60.0);
p.dc_gear_ratio         = 34.3;
p.dc_stall_kgfmm_12v    = 22.0;
p.dc_stall_Nmm_12v      = 22.0 * 9.80665;
p.dc_cont_ratio         = 0.40;
p.dc_stall_current_A    = 1.20;
p.dc_Ra_ohm             = 10.0;
p.dc_La_H               = 0.002;
p.dc_Ke_Vs_rad          = 12.0 / (250.0 * (2.0 * pi / 60.0));
p.dc_Kt_Nmm_A           = (22.0 * 9.80665) / 1.20;
p.dc_J_out_kgmm2        = 15.0;
p.f_rail_coulomb_N      = 0.35;
p.f_rail_stiction_N     = 0.55;

% Rail 100 Hz PID & Safety Parameters (uncapped full +-12 V range)
p.use_rail_pid_default  = 1;
p.rail_pid_ts           = 0.01;
p.rail_kp               = 1.5;
p.rail_kd               = 0.04;
p.rail_ki               = 0.02;
p.rail_max_pwm          = 255.0;
p.rail_stiction_pwm     = 68.0;
p.rail_vel_lpf_tau      = 0.04;
p.rail_hold_in_cnt      = 30.0;
p.rail_hold_out_cnt     = 40.0;
p.rail_settle_cnt       = 100.0;
p.rail_settle_ms        = 1200.0;
p.rail_stall_ms         = 3000.0;
p.rail_timeout_ms       = 60000.0;

% Distance- & Actuator-Speed-Scaled Trajectory Bounds (mm/s, deg/s, s)
p.traj_vmax_rail_mms    = 125.0;
p.traj_amax_rail_mms2   = 250.0;
p.traj_vmax_q0_degs     = 95.0;
p.traj_amax_q0_degs2    = 180.0;
p.traj_vmax_arm_degs    = 85.0;
p.traj_amax_arm_degs2   = 165.0;
p.traj_vmax_cart_mms    = 350.0;
p.traj_min_seg_s        = 0.30;

% Loop-2 Collinearity Angle & Differential Kinematics Reference (deg)
p.psi_loop2_deg         = atan2d(24.090210326744, -34.404385860138);

% Switched Electromagnet Payload, 2-Part Workpiece & Ground-Grid Geometry (mm, g, s)
p.pay_offset_wrist_mm   = [-30.150000000058, -34.993424308486, -2.999999999925];
p.r_payload             = 30.150000000058;
p.y_payload             = -34.993424308486;
p.pf_rel_ts_mm          = [-3.0, -39.0, 30.15];
p.y_ground_mm           = -37.34675624963291;
p.rail_x_span_mm        = [-2.86791555682047, 17.13208444317954];
p.rail_z_span_mm        = [-7.45640419615001, 992.5435958038500];
p.grid_cell_mm          = 40.0;
p.grid_nx               = 8;
p.grid_nz               = 12;
p.grid_z_min_mm         = 252.5435958038500;
p.grid_z_max_mm         = 732.5435958038500;
p.pick_cell_center_mm   = [-142.867915556820, -37.346756249633, 352.543595803850];
p.place_cell_center_mm  = [ 157.132084443180, -37.346756249633, 632.543595803850];
p.r_pf_opt_mm           = 201.790088953843;
p.use_grid_coords_default = 1;
p.pick_grid_default     = [-1, 4, 3];
p.place_grid_default    = [ 1, 4, 10];
p.piece_pastel_rgb      = [0.72, 0.84, 0.74];
p.geneh_metal_rgb       = [0.7765, 0.7569, 0.7373];
p.payload_mass_nom_g    = 100.0;
p.pick_drop_times_s     = [4.45, 11.40];
p.grip_ramp_s           = 0.05;
p.interp_mode_default   = 0;

% 2-DOF Planar Body Mass/Inertia Struct (kg, mm, kg*mm^2)
p.bodies = bodies;

% 8-Waypoint Ground-Grid Cycle [X_mm, Y_mm, Z_mm, z_rail_mm] & Timings (s)
p.waypoints_xyz = [
     12.532084443180, 161.797966978449, 213.632125803803,   0.0;
   -118.239081589480, 151.653243750367, 334.895847012313, 170.0;
   -118.239081589480,   1.653243750367, 334.895847012313, 170.0;
   -118.239081589480, 151.653243750367, 334.895847012313, 170.0;
    136.996489814148, 151.653243750367, 609.903358858638, 450.0;
    136.996489814148,  11.653243750367, 609.903358858638, 450.0;
    136.996489814148, 151.653243750367, 609.903358858638, 450.0;
     12.532084443180, 161.797966978449, 213.632125803803,   0.0
];
p.waypoint_names = char('Home', 'Above Pick', 'Pick', 'Lift', 'Above Place', 'Place / Drop', 'Retract', 'Return Home');
p.t_start_hold   = t_start_hold;
p.seg_durations  = seg_durations;
p.t_end_hold     = t_end_hold;
p.T_total        = T_total;

out = p;
if coder.target('MATLAB') && nargout == 0
    assignin('caller', 'params', out);
end
end
