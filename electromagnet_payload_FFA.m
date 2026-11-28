function [m_eff_g, magnet_on] = electromagnet_payload_FFA(t, payload_mass_g, pick_drop_s, ramp_s)
% ELECTROMAGNET_PAYLOAD_FFA Switched payload mass profile for electromagnet grip.
%   [m_eff_g, magnet_on] = electromagnet_payload_FFA(t, payload_mass_g, pick_drop_s, ramp_s)
%   Uses a C2 quintic blend over ramp_s (s) while stationary at Pick/Place.

if nargin < 4 || isempty(ramp_s)
    ramp_s = 0.05;
end

t_pick = pick_drop_s(1);
t_drop = pick_drop_s(2);

if t < t_pick
    m_eff_g   = 0.0;
    magnet_on = 0.0;
elseif t <= t_pick + ramp_s
    tau = max(0.0, min(1.0, (t - t_pick) / ramp_s));
    s   = 10.0*tau^3 - 15.0*tau^4 + 6.0*tau^5;
    m_eff_g   = payload_mass_g * s;
    magnet_on = 1.0;
elseif t < t_drop - ramp_s
    m_eff_g   = payload_mass_g;
    magnet_on = 1.0;
elseif t <= t_drop
    tau = max(0.0, min(1.0, (t - (t_drop - ramp_s)) / ramp_s));
    s   = 10.0*tau^3 - 15.0*tau^4 + 6.0*tau^5;
    m_eff_g   = payload_mass_g * (1.0 - s);
    magnet_on = 1.0;
else
    m_eff_g   = 0.0;
    magnet_on = 0.0;
end
end
