function [f_rail_N, tau_dc_Nmm] = compute_rail_EL(q4, dq4, ddq4, params, m_pay_g)
% COMPUTE_RAIL_EL Evaluates analytical Euler-Lagrange rail force (N) and 16T GT2 shaft torque (N*mm).
%   q4:   [N x 4] [z_rail_mm, th0_rad, th1_rad, a2_rad]
%   dq4:  [N x 4] [dz_rail_mms, dth0_rads, dth1_rads, da2_rads]
%   ddq4: [N x 4] [ddz_rail_mms2, ddth0_rads2, ddth1_rads2, dda2_rads2]

N = size(q4, 1);
if nargin < 5 || isempty(m_pay_g)
    m_kg_vec = zeros(N, 1);
elseif isscalar(m_pay_g)
    m_kg_vec = repmat(double(m_pay_g) / 1000.0, N, 1);
else
    m_kg_vec = double(m_pay_g(:)) / 1000.0;
end
f_rail_N = zeros(N, 1);
for k = 1:N
    f_rail_N(k) = compute_rail_EL_raw(q4(k,2), q4(k,3), q4(k,4), ...
        dq4(k,2), dq4(k,3), dq4(k,4), ddq4(k,1), ddq4(k,2), ddq4(k,3), ddq4(k,4), m_kg_vec(k));
end
tau_dc_Nmm = f_rail_N * params.r_pulley_mm;
end
