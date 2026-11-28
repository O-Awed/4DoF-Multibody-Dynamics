function [J, J_planar, w_manip, w_planar, sin_loop2] = jacobian_FFA(z_rail, th0_deg, th1_deg, a2_deg, params) %#ok<INUSL>
% JACOBIAN_FFA Analytical 4-DOF spatial Jacobian and manipulability metrics.
%   [J, J_planar, w_manip, w_planar, sin_loop2] = jacobian_FFA(z_rail, th0_deg, th1_deg, a2_deg, params)
%   Maps joint rates dq = [dz_rail (mm/s); dth0 (rad/s); dth1 (rad/s); da2 (rad/s)]
%   to end-effector Cartesian velocity v_ee = [dX; dY; dZ] (mm/s) = J * dq.

if nargin < 5 || isempty(params)
    params = params_FFA();
end

l1 = params.l1;
l2 = params.l2;
d_lat = params.d_lat;
r_fwd = params.r_ee + l1 * cosd(th1_deg) + l2 * cosd(a2_deg);

s0 = sind(th0_deg); c0 = cosd(th0_deg);
s1 = sind(th1_deg); c1 = cosd(th1_deg);
s2 = sind(a2_deg);  c2 = cosd(a2_deg);

J = [ ...
    0.0, -d_lat * s0 - r_fwd * c0,  l1 * s1 * s0,  l2 * s2 * s0; ...
    0.0,  0.0,                      l1 * c1,       l2 * c2; ...
    1.0,  d_lat * c0 - r_fwd * s0, -l1 * s1 * c0, -l2 * s2 * c0];

J_planar = [ ...
    -l1 * s1, -l2 * s2; ...
     l1 * c1,  l2 * c2];

w_manip   = sqrt(max(0.0, det(J * J.')));
w_planar  = l1 * l2 * abs(sind(a2_deg - th1_deg));
sin_loop2 = abs(sind(params.psi_loop2_deg - th1_deg));
end
