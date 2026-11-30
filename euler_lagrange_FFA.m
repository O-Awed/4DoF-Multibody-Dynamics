function [M_sym, C_sym, G_sym] = euler_lagrange_FFA(params)
%   EULER_LAGRANGE_FFA Symbolic Euler-Lagrange derivation for the 2-DOF planar arm.
%   Derives M(q, m_pay)*ddq + C(q, dq, m_pay)*dq + G(q, m_pay) = tau in
%   generalized coordinates q = [theta1; alpha2] (rad), covering all 8 base
%   planar bodies plus the switched electromagnet payload mass m_pay_kg.
%   Exports compute_torques_EL_raw.m and wraps it in compute_torques_EL.m (N*mm).

if nargin < 1 || isempty(params)
    params = params_FFA();
end

syms th1 a2 dth1 da2 m_pay_kg real
q  = [th1; a2];
dq = [dth1; da2];

g  = params.g;
l1 = params.l1;
l2 = params.l2;
rc = params.r_crank;
b  = params.bodies;

R2 = @(ang) [cos(ang), -sin(ang); sin(ang), cos(ang)];

% CoM position p_i(q) in (Z_rel, Y_rel) plane and angular speed w_i(dq)
% 1. Shoulder x3_2_1 (rotates at th1)
p23 = R2(th1) * b.c23(:);
w23 = dth1;

% 2. Crank x2_1 (rotates at a2)
p20 = R2(a2) * b.c20(:);
w20 = da2;

% 3. Rear Drive Rod x3_0_1 (pivot at crank tip, rotates at th1)
p21 = -rc * [cos(a2); sin(a2)] + R2(th1) * b.c21(:);
w21 = dth1;

% 4. Forearm x3_1_1 (pivot at elbow, rotates at a2)
p22 = l1 * [cos(th1); sin(th1)] + R2(a2) * b.c22(:);
w22 = da2;

% 5. LevelBar 1 x4_0_1 (fixed turret pivot, rotates at th1)
p24 = params.lv_pivot(:) + R2(th1) * b.c24(:);
w24 = dth1;

% 6. Level Triangle x4_1_1 (translates with elbow, zero rotation)
p25 = l1 * [cos(th1); sin(th1)] + b.c25(:);
w25 = sym(0);

% 7. LevelBar 2 x4_2_1 (pivot translates with elbow, rotates at a2)
p26 = l1 * [cos(th1); sin(th1)] + params.lv_pivot(:) + R2(a2) * b.c26(:);
w26 = da2;

% 8. End-Effector Assembly x4_3_1 unloaded (translates with wrist, zero rotation)
p27 = l1 * [cos(th1); sin(th1)] + l2 * [cos(a2); sin(a2)] + b.c27_unloaded(:);
w27 = sym(0);

% 9. Switched Electromagnet Payload (translates with wrist, point-mass CoM)
p_pay = l1 * [cos(th1); sin(th1)] + l2 * [cos(a2); sin(a2)] + [params.r_payload; params.y_payload];
w_pay = sym(0);

masses = {b.m23, b.m20, b.m21, b.m22, b.m24, b.m25, b.m26, b.m27_unloaded, m_pay_kg};
inert  = [b.I23, b.I20, b.I21, b.I22, b.I24, 0.0,   b.I26, 0.0,            0.0];
pos    = {p23,   p20,   p21,   p22,   p24,   p25,   p26,   p27,            p_pay};
omegas = {w23,   w20,   w21,   w22,   w24,   w25,   w26,   w27,            w_pay};

K = sym(0);
P = sym(0);
for i = 1:numel(masses)
    Ji = jacobian(pos{i}, q);
    vi = Ji * dq;
    K = K + sym(0.5) * masses{i} * (vi.' * vi) + sym(0.5) * inert(i) * omegas{i}^2;
    P = P + masses{i} * g * pos{i}(2); % +Y is vertically up (mm/s^2)
end

% Convert kg*mm^2/s^2 -> N*mm*rad (1 N*mm = 1e3 kg*mm^2/s^2)
K = simplify(K / sym(1000));
P = simplify(P / sym(1000));

% Mass Matrix M(q) = Hessian of K w.r.t. dq
M_sym = simplify(hessian(K, dq));

% Christoffel symbols of the first kind -> C(q, dq)
C_sym = sym(zeros(2, 2));
for i = 1:2
    for j = 1:2
        c_ij = sym(0);
        for k = 1:2
            c_ijk = sym(0.5) * (diff(M_sym(i, j), q(k)) + diff(M_sym(i, k), q(j)) - diff(M_sym(j, k), q(i)));
            c_ij = c_ij + c_ijk * dq(k);
        end
        C_sym(i, j) = simplify(c_ij);
    end
end

% Gravity vector G(q) = dP/dq
G_sym = simplify(jacobian(P, q).');

% Verify skew-symmetry of (dM/dt - 2*C) symbolically
dMdt = sym(zeros(2, 2));
for i = 1:2
    for j = 1:2
        dMdt(i, j) = jacobian(M_sym(i, j), q) * dq;
    end
end
skew_check = simplify((dMdt - 2*C_sym) + (dMdt - 2*C_sym).');
assert(isequal(skew_check, sym(zeros(2, 2))), 'Skew-symmetry check failed!');

% Export generated raw function
here = fileparts(mfilename('fullpath'));
raw_file = fullfile(here, 'compute_torques_EL_raw.m');
matlabFunction(M_sym, C_sym, G_sym, 'File', raw_file, ...
    'Vars', {th1, a2, dth1, da2, m_pay_kg}, ...
    'Outputs', {'M', 'C', 'G'});

% Write vectorized wrapper compute_torques_EL.m
wrap_file = fullfile(here, 'compute_torques_EL.m');
fid = fopen(wrap_file, 'w');
fprintf(fid, 'function [tau, M_all, C_all, G_all] = compute_torques_EL(q, dq, ddq, params, m_pay_g) %%#ok<INUSD>\n');
fprintf(fid, '%% COMPUTE_TORQUES_EL Evaluates analytical Euler-Lagrange torques for FFA.\n');
fprintf(fid, '%%   [tau, M_all, C_all, G_all] = compute_torques_EL(q, dq, ddq, params, m_pay_g)\n');
fprintf(fid, '%%   q, dq, ddq: [N x 2] matrices of [theta1, alpha2] in rad, rad/s, rad/s^2.\n');
fprintf(fid, '%%   m_pay_g:    scalar or [N x 1] switched payload mass in g (default 0).\n');
fprintf(fid, '%%   tau:        [N x 2] torques [tau_Rev5, tau_Rev7] in N*mm.\n\n');
fprintf(fid, 'N = size(q, 1);\n');
fprintf(fid, 'if nargin < 5 || isempty(m_pay_g)\n');
fprintf(fid, '    m_kg_vec = zeros(N, 1);\n');
fprintf(fid, 'elseif isscalar(m_pay_g)\n');
fprintf(fid, '    m_kg_vec = repmat(double(m_pay_g) / 1000.0, N, 1);\n');
fprintf(fid, 'else\n');
fprintf(fid, '    m_kg_vec = double(m_pay_g(:)) / 1000.0;\n');
fprintf(fid, 'end\n');
fprintf(fid, 'tau   = zeros(N, 2);\n');
fprintf(fid, 'M_all = zeros(2, 2, N);\n');
fprintf(fid, 'C_all = zeros(2, 2, N);\n');
fprintf(fid, 'G_all = zeros(N, 2);\n\n');
fprintf(fid, 'for k = 1:N\n');
fprintf(fid, '    [M_k, C_k, G_k] = compute_torques_EL_raw(q(k,1), q(k,2), dq(k,1), dq(k,2), m_kg_vec(k));\n');
fprintf(fid, '    tau_k = M_k * ddq(k, :).'' + C_k * dq(k, :).'' + G_k;\n');
fprintf(fid, '    tau(k, :)      = tau_k.'';\n');
fprintf(fid, '    M_all(:, :, k) = M_k;\n');
fprintf(fid, '    C_all(:, :, k) = C_k;\n');
fprintf(fid, '    G_all(k, :)    = G_k.'';\n');
fprintf(fid, 'end\n');
fprintf(fid, 'end\n');
fclose(fid);

%% Symbolic 4-DOF Euler-Lagrange Rail Generalized Force (N) & 16T GT2 DC Shaft Torque (N*mm)
syms z_rail dz_rail ddz_rail th0 dth0 ddth0 ddth1 dda2 real
q4   = [z_rail; th0; th1; a2];
dq4  = [dz_rail; dth0; dth1; da2];
ddq4 = [ddz_rail; ddth0; ddth1; dda2];

% World +Z positions (mm) of carriage, turret, 8 arm bodies, and switched payload
Z_bodies = cell(1, 11);
m_bodies = cell(1, 11);

% 1. Carriage x0_1
Z_bodies{1} = z_rail;
m_bodies{1} = b.m0;

% 2. Turret x1_1
Z_bodies{2} = params.z_turret0 + z_rail + b.c1_xz(1) * sin(th0) + b.c1_xz(2) * cos(th0);
m_bodies{2} = b.m1;

% 3..11. 8 planar linkage bodies + switched payload
r_const = zeros(1, 9);
r_const(7) = -2.0 * params.lv_pivot(1); % CAD 4-2-1 pivot offset match
for i = 1:9
    r_i = params.r_ee + pos{i}(1) + r_const(i);
    Z_bodies{2 + i} = params.z_turret0 + z_rail + b.x_lat(i) * sin(th0) + r_i * cos(th0);
    m_bodies{2 + i} = masses{i};
end

% Translational +Z kinetic energy -> d/dt(dK/ddz_rail) - dK/dz_rail (1 N = 1e3 kg*mm/s^2)
f_rail_sym = sym(0);
for i = 1:numel(Z_bodies)
    JZ_i = jacobian(Z_bodies{i}, q4);
    dZ_i = JZ_i * dq4;
    ddZ_i = JZ_i * ddq4 + jacobian(dZ_i, q4) * dq4;
    f_rail_sym = f_rail_sym + m_bodies{i} * ddZ_i;
end
f_rail_sym = simplify(f_rail_sym / sym(1000));

raw_rail_file = fullfile(here, 'compute_rail_EL_raw.m');
matlabFunction(f_rail_sym, 'File', raw_rail_file, ...
    'Vars', {th0, th1, a2, dth0, dth1, da2, ddz_rail, ddth0, ddth1, dda2, m_pay_kg}, ...
    'Outputs', {'f_rail_N'});

wrap_rail_file = fullfile(here, 'compute_rail_EL.m');
fidR = fopen(wrap_rail_file, 'w');
fprintf(fidR, 'function [f_rail_N, tau_dc_Nmm] = compute_rail_EL(q4, dq4, ddq4, params, m_pay_g)\n');
fprintf(fidR, '%% COMPUTE_RAIL_EL Evaluates analytical Euler-Lagrange rail force (N) and 16T GT2 shaft torque (N*mm).\n');
fprintf(fidR, '%%   q4:   [N x 4] [z_rail_mm, th0_rad, th1_rad, a2_rad]\n');
fprintf(fidR, '%%   dq4:  [N x 4] [dz_rail_mms, dth0_rads, dth1_rads, da2_rads]\n');
fprintf(fidR, '%%   ddq4: [N x 4] [ddz_rail_mms2, ddth0_rads2, ddth1_rads2, dda2_rads2]\n\n');
fprintf(fidR, 'N = size(q4, 1);\n');
fprintf(fidR, 'if nargin < 5 || isempty(m_pay_g)\n');
fprintf(fidR, '    m_kg_vec = zeros(N, 1);\n');
fprintf(fidR, 'elseif isscalar(m_pay_g)\n');
fprintf(fidR, '    m_kg_vec = repmat(double(m_pay_g) / 1000.0, N, 1);\n');
fprintf(fidR, 'else\n');
fprintf(fidR, '    m_kg_vec = double(m_pay_g(:)) / 1000.0;\n');
fprintf(fidR, 'end\n');
fprintf(fidR, 'f_rail_N = zeros(N, 1);\n');
fprintf(fidR, 'for k = 1:N\n');
fprintf(fidR, '    f_rail_N(k) = compute_rail_EL_raw(q4(k,2), q4(k,3), q4(k,4), ...\n');
fprintf(fidR, '        dq4(k,2), dq4(k,3), dq4(k,4), ddq4(k,1), ddq4(k,2), ddq4(k,3), ddq4(k,4), m_kg_vec(k));\n');
fprintf(fidR, 'end\n');
fprintf(fidR, 'tau_dc_Nmm = f_rail_N * params.r_pulley_mm;\n');
fprintf(fidR, 'end\n');
fclose(fidR);
end
