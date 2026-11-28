function [tau, M_all, C_all, G_all] = compute_torques_EL(q, dq, ddq, params, m_pay_g) %#ok<INUSD>
% COMPUTE_TORQUES_EL Evaluates analytical Euler-Lagrange torques for FFA.
%   [tau, M_all, C_all, G_all] = compute_torques_EL(q, dq, ddq, params, m_pay_g)
%   q, dq, ddq: [N x 2] matrices of [theta1, alpha2] in rad, rad/s, rad/s^2.
%   m_pay_g:    scalar or [N x 1] switched payload mass in g (default 0).
%   tau:        [N x 2] torques [tau_Rev5, tau_Rev7] in N*mm.

N = size(q, 1);
if nargin < 5 || isempty(m_pay_g)
    m_kg_vec = zeros(N, 1);
elseif isscalar(m_pay_g)
    m_kg_vec = repmat(double(m_pay_g) / 1000.0, N, 1);
else
    m_kg_vec = double(m_pay_g(:)) / 1000.0;
end
tau   = zeros(N, 2);
M_all = zeros(2, 2, N);
C_all = zeros(2, 2, N);
G_all = zeros(N, 2);

for k = 1:N
    [M_k, C_k, G_k] = compute_torques_EL_raw(q(k,1), q(k,2), dq(k,1), dq(k,2), m_kg_vec(k));
    tau_k = M_k * ddq(k, :).' + C_k * dq(k, :).' + G_k;
    tau(k, :)      = tau_k.';
    M_all(:, :, k) = M_k;
    C_all(:, :, k) = C_k;
    G_all(k, :)    = G_k.';
end
end
