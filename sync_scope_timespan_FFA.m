function sync_scope_timespan_FFA()
% SYNC_SCOPE_TIMESPAN_FFA Updates Simulink Scope TimeSpan to exact cycle end time.
%   Uses only documented ScopeConfiguration public properties.

mdl = 'FFA';
if ~bdIsLoaded(mdl)
    return;
end

tEnd = get_param(mdl, 'SimulationTime');
if ~isnumeric(tEnd) || ~isscalar(tEnd) || tEnd <= 0
    return;
end

scopeNames = { ...
    'Logging_and_Scopes/Scope_Cartesian', ...
    'Logging_and_Scopes/Scope_Joint_States', ...
    'Logging_and_Scopes/Scope_Joint_Efforts', ...
    'Logging_and_Scopes/Scope_DC_Motor', ...
    'Logging_and_Scopes/Scope_Power_Energy'};

spanStr = num2str(tEnd, '%.6g');
for k = 1:numel(scopeNames)
    sPath = [mdl '/' scopeNames{k}];
    if isempty(find_system(mdl, 'LookUnderMasks', 'all', 'FollowLinks', 'off', 'Name', get_param(sPath, 'Name')))
        continue;
    end
    sc = get_param(sPath, 'ScopeConfiguration');
    props = properties(sc);
    if any(strcmp(props, 'TimeSpan'))
        try
            sc.TimeSpan = spanStr;
        catch
            try
                sc.TimeSpan = tEnd;
            catch
            end
        end
    end
end
end
