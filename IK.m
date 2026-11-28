function [z_rail, th0_deg, th1_deg, a2_deg, q0_deg, q5_deg, q7_deg, valid] = IK(X, Y, Z, z_rail_in, params)
%   IK Analytical 4-DOF Inverse Kinematics (all linear units in mm).
%   [z_rail, th0_deg, th1_deg, a2_deg, q0_deg, q5_deg, q7_deg, valid] = IK(X, Y, Z, z_rail_in, params)
%   X, Y, Z, z_rail_in, z_rail: mm | angles: deg

if nargin < 5 || isempty(params)
    params = params_FFA();
end

z_rail = z_rail_in;
dx = X - params.x_turret;
dz = Z - (params.z_turret0 + z_rail);

rho2 = dx.^2 + dz.^2;
lat_ok = rho2 > (params.d_lat^2 + 1e-6);

r_fwd = sqrt(max(0.0, rho2 - params.d_lat^2));
th0_deg = atan2d(-r_fwd .* dx + params.d_lat .* dz, ...
                  params.d_lat .* dx + r_fwd .* dz);

r_arm = r_fwd - params.r_ee;
y_arm = Y - params.y_shoulder - params.y_ee;

D2 = r_arm.^2 + y_arm.^2;
c2_raw = (D2 - params.l1^2 - params.l2^2) ./ (2.0 * params.l1 * params.l2);
reach_ok = (c2_raw >= -1.0 - 1e-9) & (c2_raw <= 1.0 + 1e-9);
c2 = min(max(c2_raw, -1.0), 1.0);

% Elbow-up branch: th2 <= 0
th2_rad = -acos(c2);
th1_rad = atan2(y_arm, r_arm) - atan2(params.l2 .* sin(th2_rad), params.l1 + params.l2 .* cos(th2_rad));
a2_rad  = th1_rad + th2_rad;

th1_deg = th1_rad * (180.0 / pi);
a2_deg  = a2_rad  * (180.0 / pi);

q0_deg = params.s0 .* th0_deg;
q5_deg = params.s5 .* (th1_deg - 90.0);
q7_deg = params.s7 .* (a2_deg  - 90.0);
sep    = q5_deg - q7_deg;

valid = lat_ok & reach_ok & ...
        (z_rail >= params.z_rail_min - 1e-6) & (z_rail <= params.z_rail_max + 1e-6) & ...
        (q0_deg >= params.q0_min - 1e-9)     & (q0_deg <= params.q0_max + 1e-9)     & ...
        (q5_deg >= params.q5_min - 1e-9)     & (q5_deg <= params.q5_max + 1e-9)     & ...
        (q7_deg >= params.q7_min - 1e-9)     & (q7_deg <= params.q7_max + 1e-9)     & ...
        (sep    >= params.sep_min - 1e-9)    & (sep    <= params.sep_max + 1e-9);
end
