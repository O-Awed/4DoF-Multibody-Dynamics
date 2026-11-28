function [q, dq, ddq] = quintic_traj(t, waypoints, seg_durations, t_start_hold)
% QUINTIC_TRAJ Multi-waypoint quintic polynomial trajectory generator.
%   [q, dq, ddq] = quintic_traj(t, waypoints, seg_durations, t_start_hold)
%   waypoints:     [N_wp x D] matrix of waypoints
%   seg_durations: [1 x (N_wp - 1)] positive durations (s)
%   t_start_hold:  initial hold duration before moving (s), default 0
%   Returns [numel(t) x D] matrices (or [1 x D] for scalar t).
%   Zero velocity and zero acceleration at every waypoint boundary.

if nargin < 4
    t_start_hold = 0.0;
end

[n_wp, n_dim] = size(waypoints);
n_seg = n_wp - 1;
n_t   = numel(t);
t_col = t(:);

q   = zeros(n_t, n_dim);
dq  = zeros(n_t, n_dim);
ddq = zeros(n_t, n_dim);

% Build cumulative segment start times
t_edges = zeros(1, n_seg + 1);
t_edges(1) = t_start_hold;
for k = 1:n_seg
    t_edges(k + 1) = t_edges(k) + seg_durations(k);
end

for i = 1:n_t
    ti = t_col(i);
    if ti <= t_edges(1)
        q(i, :) = waypoints(1, :);
    elseif ti >= t_edges(n_seg + 1)
        q(i, :) = waypoints(n_wp, :);
    else
        seg_idx = n_seg;
        for k = 1:n_seg
            if ti < t_edges(k + 1)
                seg_idx = k;
                break;
            end
        end
        T_k = seg_durations(seg_idx);
        tau = (ti - t_edges(seg_idx)) / T_k;
        tau2 = tau * tau;
        tau3 = tau2 * tau;
        tau4 = tau3 * tau;
        tau5 = tau4 * tau;

        s   = 10.0 * tau3 - 15.0 * tau4 + 6.0 * tau5;
        ds  = (30.0 * tau2 - 60.0 * tau3 + 30.0 * tau4) / T_k;
        dds = (60.0 * tau  - 180.0 * tau2 + 120.0 * tau3) / (T_k * T_k);

        delta = waypoints(seg_idx + 1, :) - waypoints(seg_idx, :);
        q(i, :)   = waypoints(seg_idx, :) + s .* delta;
        dq(i, :)  = ds  .* delta;
        ddq(i, :) = dds .* delta;
    end
end
end
