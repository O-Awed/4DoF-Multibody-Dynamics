function [X, Y, Z, r_fwd, valid] = FK(z_rail, th0_deg, th1_deg, a2_deg, params)
%   FK Analytical 4-DOF Forward Kinematics (all linear units in mm).
%   [X, Y, Z, r_fwd, valid] = FK(z_rail, th0_deg, th1_deg, a2_deg, params)
%   z_rail, X, Y, Z, r_fwd: mm | th0_deg, th1_deg, a2_deg: deg

if nargin < 5 || isempty(params)
    params = params_FFA();
end

r_fwd = params.r_ee + params.l1 .* cosd(th1_deg) + params.l2 .* cosd(a2_deg);
Y     = params.y_shoulder + params.y_ee + params.l1 .* sind(th1_deg) + params.l2 .* sind(a2_deg);
X     = params.x_turret + params.d_lat .* cosd(th0_deg) - r_fwd .* sind(th0_deg);
Z     = params.z_turret0 + z_rail + params.d_lat .* sind(th0_deg) + r_fwd .* cosd(th0_deg);

q0_deg = params.s0 .* th0_deg;
q5_deg = params.s5 .* (th1_deg - 90.0);
q7_deg = params.s7 .* (a2_deg - 90.0);
sep    = q5_deg - q7_deg;

valid = (z_rail >= params.z_rail_min - 1e-6) & (z_rail <= params.z_rail_max + 1e-6) & ...
        (q0_deg >= params.q0_min - 1e-9)     & (q0_deg <= params.q0_max + 1e-9)     & ...
        (q5_deg >= params.q5_min - 1e-9)     & (q5_deg <= params.q5_max + 1e-9)     & ...
        (q7_deg >= params.q7_min - 1e-9)     & (q7_deg <= params.q7_max + 1e-9)     & ...
        (sep    >= params.sep_min - 1e-9)    & (sep    <= params.sep_max + 1e-9);
end
