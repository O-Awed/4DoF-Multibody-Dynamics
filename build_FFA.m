function build_FFA()
% BUILD_FFA Programmatically constructs cleanly routed FFA.slx
%   Preserves all passive CAD state targets from FA4_ref.slx, encapsulates the
%   Simscape Multibody tree into `3_FFA_Plant`, and builds `1_Trajectory_Planner`,
%   `2_IK_and_Limit_Guard`, and `4_Logging_and_Scopes` in a clean left-to-right
%   layout with zero crossing wires or overlapping blocks.

here = fileparts(mfilename('fullpath'));
cd(here);

refModel = fullfile(here, 'FA4_ref.slx');
tgtModel = fullfile(here, 'FFA.slx');
mdlName  = 'FFA';

if bdIsLoaded(mdlName)
    close_system(mdlName, 0);
end
bdclose('all');
if exist(tgtModel, 'file')
    delete(tgtModel);
end
copyfile(refModel, tgtModel);

% Load data into base workspace so Simscape compiles cleanly
evalin('base', 'FA4_DataFile; params_FFA; if ~exist(''damping_scale'',''var''), damping_scale = 1; end');

load_system(tgtModel);

% Fix ModelWorkspace path & PreLoadFcn
hws = get_param(mdlName, 'ModelWorkspace');
hws.DataSource = 'MATLAB File';
hws.FileName   = 'FA4_DataFile.m';
reload(hws);

set_param(mdlName, 'PreLoadFcn', ...
    'FA4_DataFile; params_FFA; if ~exist(''damping_scale'',''var''), damping_scale = 1; end');

% Solver configuration
params = params_FFA();
generate_ground_grid_stl(params);
set_param(mdlName, ...
    'StopTime', num2str(params.T_total, '%.6g'), ...
    'SolverType', 'Variable-step', ...
    'SolverName', 'ode23t', ...
    'RelTol', '1e-5', ...
    'AbsTol', '1e-6', ...
    'MaxStep', '0.01');

%% 1. Configure Active Joints & Add Transform Sensor in FA4_ref Base
% Verify passive joints are NOT touched, configure active joints only
activeJoints = {'Prismatic', 'Revolute', 'Revolute5', 'Revolute7'};
for k = 1:numel(activeJoints)
    jPath = [mdlName '/' activeJoints{k}];
    set_param(jPath, ...
        'MotionActuationMode', 'InputMotion', ...
        'TorqueActuationMode', 'ComputedTorque', ...
        'SensePosition', 'on', ...
        'SenseVelocity', 'on', ...
        'SenseTorqueForce', 'on');
    if strcmp(activeJoints{k}, 'Prismatic')
        set_param(jPath, ...
            'DampingCoefficient', 'damping_scale * params.b_rail', ...
            'DampingCoefficientUnits', 'N/(mm/s)');
    else
        set_param(jPath, ...
            'DampingCoefficient', 'damping_scale * params.b_servo', ...
            'DampingCoefficientUnits', 'N*mm/(rad/s)');
    end
end

% Check whether Transform Sensor already exists in FA4_ref; if not, add it
tsBlk = find_system(mdlName, 'SearchDepth', 1, 'Name', 'Transform Sensor');
if isempty(tsBlk)
    tsPath = [mdlName '/Transform Sensor'];
    add_block('sm_lib/Frames and Transforms/Transform Sensor', tsPath, ...
        'Position', [1880, 260, 1960, 350]);
    set_param(tsPath, ...
        'MeasurementFrame', 'World', ...
        'SenseR', 'on', ...
        'SenseX', 'on', ...
        'SenseY', 'on', ...
        'SenseZ', 'on', ...
        'SenseAngle', 'off');
    % Wire B -> World/RConn1, F -> x4_3_1_RIGID/LConn2 (joint Revolute3 follower side)
    phTS  = get_param(tsPath, 'PortHandles');
    phW   = get_param([mdlName '/World'], 'PortHandles');
    phEE  = get_param([mdlName '/x4_3_1_RIGID'], 'PortHandles');
    add_line(mdlName, phW.RConn(1), phTS.LConn(1), 'autorouting', 'on');
    add_line(mdlName, phEE.LConn(2), phTS.RConn(1), 'autorouting', 'on');
else
    tsPath = tsBlk{1};
    set_param(tsPath, ...
        'MeasurementFrame', 'World', ...
        'SenseR', 'on', ...
        'SenseX', 'on', ...
        'SenseY', 'on', ...
        'SenseZ', 'on', ...
        'SenseAngle', 'off');
end

%% 2. Add Simulink-PS & PS-Simulink Converters + Plant Interface Inside 3_FFA_Plant
% Group all existing blocks into `3_FFA_Plant` first
allPlantBlks = find_system(mdlName, 'SearchDepth', 1, 'Type', 'Block');
allPlantHandles = get_param(allPlantBlks, 'Handle');
if iscell(allPlantHandles)
    allPlantHandles = cell2mat(allPlantHandles);
end
Simulink.BlockDiagram.createSubsystem(allPlantHandles, 'Name', 'FFA_Plant');
plantSub = [mdlName '/FFA_Plant'];

% Remove any physical Conn ports automatically exposed by createSubsystem
% for not-yet-wired converter ports (we wire converters directly inside 3_FFA_Plant)
pmio = find_system(plantSub, 'SearchDepth', 1, 'BlockType', 'PMIOPort');
for k = 1:numel(pmio)
    phP = get_param(pmio{k}, 'PortHandles');
    pList = [phP.LConn, phP.RConn];
    for pIdx = 1:numel(pList)
        lnH = get_param(pList(pIdx), 'Line');
        if lnH ~= -1
            delete_line(lnH);
        end
    end
    delete_block(pmio{k});
end

% Configure Inports (4 scalar commands entering on the left edge)
inNames  = {'z_rail_mm', 'q0_deg', 'q5_deg', 'q7_deg'};
inUnits  = {'mm', 'deg', 'deg', 'deg'};
jointNms = {'Prismatic', 'Revolute', 'Revolute5', 'Revolute7'};

for k = 1:4
    yPos = 350 + (k - 1) * 90;
    inPath = [plantSub '/' inNames{k}];
    add_block('simulink/Sources/In1', inPath, 'Position', [40, yPos, 70, yPos + 18]);
    convPath = [plantSub '/SL_PS_' inNames{k}];
    add_block('nesl_utility/Simulink-PS Converter', convPath, ...
        'Position', [130, yPos - 2, 165, yPos + 20]);
    set_param(convPath, ...
        'Unit', inUnits{k}, ...
        'AffineConversion', 'off', ...
        'FilteringAndDerivatives', 'filter', ...
        'SimscapeFilterOrder', '2', ...
        'InputFilterTimeConstant', 'params.filter_tau');

    phIn   = get_param(inPath, 'PortHandles');
    phConv = get_param(convPath, 'PortHandles');
    phJnt  = get_param([plantSub '/' jointNms{k}], 'PortHandles');
    add_line(plantSub, phIn.Outport(1), phConv.Inport(1), 'autorouting', 'on');
    add_line(plantSub, phConv.RConn(1), phJnt.LConn(2), 'autorouting', 'on');
end

% Add PS-Simulink Converters & Structured Bus Outputs on the right edge of 3_FFA_Plant
% 2a. End-effector pose bus: x_mm, y_mm, z_mm, q_tilt_deg
busEEPath = [plantSub '/Bus_EE_Pose'];
add_block('simulink/Signal Routing/Bus Creator', busEEPath, ...
    'Position', [2360, 120, 2370, 280], 'Inputs', '4');
outEEPath = [plantSub '/ee_pose'];
add_block('simulink/Sinks/Out1', outEEPath, 'Position', [2440, 191, 2470, 209]);
add_line(plantSub, get_param(busEEPath, 'PortHandles').Outport(1), ...
    get_param(outEEPath, 'PortHandles').Inport(1), 'autorouting', 'on');

tsRConn = get_param([plantSub '/Transform Sensor'], 'PortHandles').RConn;
% RConn(1) is F frame, RConn(2:5) are R, X, Y, Z
psRPath = [plantSub '/PS_SL_R'];
add_block('nesl_utility/PS-Simulink Converter', psRPath, 'Position', [2050, 125, 2085, 145]);
set_param(psRPath, 'Unit', '1');
add_line(plantSub, tsRConn(2), get_param(psRPath, 'PortHandles').LConn(1), 'autorouting', 'on');

tiltFcnPath = [plantSub '/Tilt_From_R'];
add_block('simulink/User-Defined Functions/MATLAB Function', tiltFcnPath, ...
    'Position', [2135, 112, 2245, 158]);
set_emf_script(mdlName, tiltFcnPath, [ ...
    'function q_tilt_deg = tilt_from_R(R)' newline ...
    '% Compute deviation of end-effector +Y axis from World +Y (deg).' newline ...
    'Rmat = reshape(R, 3, 3);' newline ...
    'q_tilt_deg = atan2d(hypot(Rmat(2,1), Rmat(2,3)), Rmat(2,2));' newline ...
    'end']);
add_line(plantSub, get_param(psRPath, 'PortHandles').Outport(1), ...
    get_param(tiltFcnPath, 'PortHandles').Inport(1), 'autorouting', 'on');

tsCoordNames = {'x_mm', 'y_mm', 'z_mm'};
for k = 1:3
    yPos = 170 + (k - 1) * 40;
    psPath = [plantSub '/PS_SL_' tsCoordNames{k}];
    add_block('nesl_utility/PS-Simulink Converter', psPath, ...
        'Position', [2050, yPos, 2085, yPos + 20]);
    set_param(psPath, 'Unit', 'mm');
    add_line(plantSub, tsRConn(2 + k), get_param(psPath, 'PortHandles').LConn(1), 'autorouting', 'on');
    ln = add_line(plantSub, get_param(psPath, 'PortHandles').Outport(1), ...
        get_param(busEEPath, 'PortHandles').Inport(k), 'autorouting', 'on');
    set_param(ln, 'Name', tsCoordNames{k});
end
lnTilt = add_line(plantSub, get_param(tiltFcnPath, 'PortHandles').Outport(1), ...
    get_param(busEEPath, 'PortHandles').Inport(4), 'autorouting', 'on');
set_param(lnTilt, 'Name', 'q_tilt_deg');

% 2b. Joint states bus (8 signals) & Joint efforts bus (4 signals)
busJSPath = [plantSub '/Bus_Joint_States'];
add_block('simulink/Signal Routing/Bus Creator', busJSPath, ...
    'Position', [2360, 320, 2370, 620], 'Inputs', '8');
outJSPath = [plantSub '/joint_states'];
add_block('simulink/Sinks/Out1', outJSPath, 'Position', [2440, 461, 2470, 479]);
add_line(plantSub, get_param(busJSPath, 'PortHandles').Outport(1), ...
    get_param(outJSPath, 'PortHandles').Inport(1), 'autorouting', 'on');

busJEPath = [plantSub '/Bus_Joint_Efforts'];
add_block('simulink/Signal Routing/Bus Creator', busJEPath, ...
    'Position', [2360, 660, 2370, 820], 'Inputs', '4');
outJEPath = [plantSub '/joint_efforts'];
add_block('simulink/Sinks/Out1', outJEPath, 'Position', [2440, 731, 2470, 749]);
add_line(plantSub, get_param(busJEPath, 'PortHandles').Outport(1), ...
    get_param(outJEPath, 'PortHandles').Inport(1), 'autorouting', 'on');

posSigNames = {'z_rail_mm', 'q0_deg', 'q5_deg', 'q7_deg'};
velSigNames = {'v_rail_mms', 'w0_degs', 'w5_degs', 'w7_degs'};
effSigNames = {'f_rail_N', 't0_Nmm', 't5_Nmm', 't7_Nmm'};
posUnits    = {'mm', 'deg', 'deg', 'deg'};
velUnits    = {'mm/s', 'deg/s', 'deg/s', 'deg/s'};
effUnits    = {'N', 'N*mm', 'N*mm', 'N*mm'};

for k = 1:4
    jRConn = get_param([plantSub '/' jointNms{k}], 'PortHandles').RConn;
    % RConn(1) is Follower mechanical frame; RConn(2)=q/p, RConn(3)=w/v, RConn(4)=t/f
    yBase = 320 + (k - 1) * 75;

    psP = [plantSub '/PS_SL_' posSigNames{k}];
    add_block('nesl_utility/PS-Simulink Converter', psP, 'Position', [2050, yBase, 2085, yBase + 18]);
    set_param(psP, 'Unit', posUnits{k});
    add_line(plantSub, jRConn(2), get_param(psP, 'PortHandles').LConn(1), 'autorouting', 'on');
    lnP = add_line(plantSub, get_param(psP, 'PortHandles').Outport(1), ...
        get_param(busJSPath, 'PortHandles').Inport(2*k - 1), 'autorouting', 'on');
    set_param(lnP, 'Name', posSigNames{k});

    psV = [plantSub '/PS_SL_' velSigNames{k}];
    add_block('nesl_utility/PS-Simulink Converter', psV, 'Position', [2050, yBase + 28, 2085, yBase + 46]);
    set_param(psV, 'Unit', velUnits{k});
    add_line(plantSub, jRConn(3), get_param(psV, 'PortHandles').LConn(1), 'autorouting', 'on');
    lnV = add_line(plantSub, get_param(psV, 'PortHandles').Outport(1), ...
        get_param(busJSPath, 'PortHandles').Inport(2*k), 'autorouting', 'on');
    set_param(lnV, 'Name', velSigNames{k});

    yEff = 665 + (k - 1) * 38;
    psE = [plantSub '/PS_SL_' effSigNames{k}];
    add_block('nesl_utility/PS-Simulink Converter', psE, 'Position', [2050, yEff, 2085, yEff + 18]);
    set_param(psE, 'Unit', effUnits{k});
    add_line(plantSub, jRConn(4), get_param(psE, 'PortHandles').LConn(1), 'autorouting', 'on');
    lnE = add_line(plantSub, get_param(psE, 'PortHandles').Outport(1), ...
        get_param(busJEPath, 'PortHandles').Inport(k), 'autorouting', 'on');
    set_param(lnE, 'Name', effSigNames{k});
end

% 2c. Switched Electromagnet Payload attached to wrist frame of x4_3_1_RIGID
clkPay   = [plantSub '/Clock_Pay'];
frmMass  = [plantSub '/From_payload_g'];
frmTimes = [plantSub '/From_pick_drop'];
emTrig   = [plantSub '/Electromagnet_Trigger'];
busPay   = [plantSub '/Bus_Payload_State'];
gotoPay  = [plantSub '/Goto_payload_state'];
slpsPay  = [plantSub '/SL_PS_Payload_g'];
vmPay    = [plantSub '/Switched_Payload'];
tfPay    = [plantSub '/Pay_Offset_TF'];

add_block('simulink/Sources/Clock', clkPay, 'Position', [1750, 293, 1770, 313]);
add_block('simulink/Signal Routing/From', frmMass, ...
    'Position', [1725, 335, 1795, 355], 'GotoTag', 'payload_mass_g', 'ShowName', 'off');
add_block('simulink/Signal Routing/From', frmTimes, ...
    'Position', [1725, 375, 1795, 395], 'GotoTag', 'pick_drop_s', 'ShowName', 'off');
add_block('simulink/User-Defined Functions/MATLAB Function', emTrig, ...
    'Position', [1845, 285, 2005, 405]);
set_emf_script(mdlName, emTrig, [ ...
    'function [m_payload_g, magnet_on] = electromagnet_trigger(t, payload_mass_g, pick_drop_s)' newline ...
    '% Switched electromagnet payload profile (g).' newline ...
    'p = params_FFA();' newline ...
    '[m_payload_g, magnet_on] = electromagnet_payload_FFA(t, payload_mass_g, pick_drop_s, p.grip_ramp_s);' newline ...
    'end']);
add_block('simulink/Signal Routing/Bus Creator', busPay, 'Position', [2050, 338, 2055, 398], 'Inputs', '2');
add_block('simulink/Signal Routing/Goto', gotoPay, ...
    'Position', [2095, 358, 2180, 378], 'GotoTag', 'payload_state', 'TagVisibility', 'global', 'ShowName', 'off');
add_block('nesl_utility/Simulink-PS Converter', slpsPay, ...
    'Position', [2075, 295, 2110, 315], 'Unit', 'g', 'AffineConversion', 'off', ...
    'FilteringAndDerivatives', 'filter', 'SimscapeFilterOrder', '2', 'InputFilterTimeConstant', 'params.filter_tau');
add_block('sm_lib/Body Elements/Variable Mass/General Variable Mass', vmPay, ...
    'Position', [2160, 285, 2205, 325], 'VariableInertiaType', 'PointMass', 'MassType', 'TimeVarying', ...
    'CenterOfMassType', 'Constant', 'CenterOfMass', '[0 0 0]', 'CenterOfMassUnits', 'mm', ...
    'GraphicVisPropType', 'SimpleVisualProperties', 'GraphicOpacity', '0.0');
add_block('sm_lib/Frames and Transforms/Rigid Transform', tfPay, ...
    'Position', [2160, 210, 2200, 250], 'RotationMethod', 'None', 'TranslationMethod', 'Cartesian', ...
    'TranslationCartesianOffset', 'params.pay_offset_wrist_mm', 'TranslationCartesianOffsetUnits', 'mm');

phEM   = get_param(emTrig,  'PortHandles');
phBusP = get_param(busPay,  'PortHandles');
phSlPs = get_param(slpsPay, 'PortHandles');
phVM   = get_param(vmPay,   'PortHandles');
phTF   = get_param(tfPay,   'PortHandles');
phEE_B = get_param([plantSub '/x4_3_1_RIGID'], 'PortHandles');
add_line(plantSub, get_param(clkPay,   'PortHandles').Outport(1), phEM.Inport(1), 'autorouting', 'on');
add_line(plantSub, get_param(frmMass,  'PortHandles').Outport(1), phEM.Inport(2), 'autorouting', 'on');
add_line(plantSub, get_param(frmTimes, 'PortHandles').Outport(1), phEM.Inport(3), 'autorouting', 'on');
add_line(plantSub, phEM.Outport(1), phSlPs.Inport(1), 'autorouting', 'on');
lnMP = add_line(plantSub, phEM.Outport(1), phBusP.Inport(1), 'autorouting', 'on'); set_param(lnMP, 'Name', 'm_payload_g');
lnGP = add_line(plantSub, phEM.Outport(2), phBusP.Inport(2), 'autorouting', 'on'); set_param(lnGP, 'Name', 'magnet_on');
add_line(plantSub, phBusP.Outport(1), get_param(gotoPay, 'PortHandles').Inport(1), 'autorouting', 'on');
add_line(plantSub, phSlPs.RConn(1), phVM.LConn(1), 'autorouting', 'on');
add_line(plantSub, phEE_B.LConn(2), phTF.LConn(1), 'autorouting', 'on');
add_line(plantSub, phTF.RConn(1),   phVM.RConn(1), 'autorouting', 'on');

% 2d. Decoupled 3D 2-Part Workpiece (PieceFinal + Geneh) & Dual 8x12 Ground Grid
eeSys = [plantSub '/x4_3_1_RIGID'];
detachList = {'PieceFinal_1_RIGID', 'Geneh_1_RIGID'};
for dIdx = 1:numel(detachList)
    blkN = detachList{dIdx};
    if ~isempty(find_system(eeSys, 'SearchDepth', 1, 'Name', blkN))
        blkPath = [eeSys '/' blkN];
        pc = get_param(blkPath, 'PortConnectivity');
        tfToDelete = '';
        for kPC = 1:numel(pc)
            cands = [pc(kPC).SrcBlock, pc(kPC).DstBlock];
            for cH = cands(:)'
                if cH ~= -1
                    cand = getfullname(cH);
                    if contains(cand, 'Transform')
                        tfToDelete = cand;
                    end
                end
            end
        end
        phB = get_param(blkPath, 'PortHandles');
        for p = [phB.LConn, phB.RConn]
            lh = get_param(p, 'Line'); if lh ~= -1, delete_line(lh); end
        end
        delete_block(blkPath);
        if ~isempty(tfToDelete) && ~isempty(find_system(eeSys, 'SearchDepth', 1, 'Name', get_param(tfToDelete, 'Name')))
            phT = get_param(tfToDelete, 'PortHandles');
            for p = [phT.LConn, phT.RConn]
                lh = get_param(p, 'Line'); if lh ~= -1, delete_line(lh); end
            end
            delete_block(tfToDelete);
        end
    end
end

fWP  = [plantSub '/From_wp_xyz'];   fDur = [plantSub '/From_seg_dur'];
fHld = [plantSub '/From_t_hold'];   fMod = [plantSub '/From_interp_mode_P'];
add_block('simulink/Signal Routing/From', fWP,  'Position', [1725, 435, 1795, 453], 'GotoTag', 'wp_xyz_mm',   'ShowName', 'off');
add_block('simulink/Signal Routing/From', fDur, 'Position', [1725, 463, 1795, 481], 'GotoTag', 'seg_dur_s',   'ShowName', 'off');
add_block('simulink/Signal Routing/From', fHld, 'Position', [1725, 491, 1795, 509], 'GotoTag', 't_hold_s',    'ShowName', 'off');
add_block('simulink/Signal Routing/From', fMod, 'Position', [1725, 519, 1795, 537], 'GotoTag', 'interp_mode', 'ShowName', 'off');
wpFcn = [plantSub '/Workpiece_3D_Pose'];
add_block('simulink/User-Defined Functions/MATLAB Function', wpFcn, 'Position', [1845, 430, 2005, 580]);
set_emf_script(mdlName, wpFcn, [ ...
    'function [px_mm, py_mm, pz_mm] = workpiece_3d_pose(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, pick_drop_s)' newline ...
    '% Stateless 3D Pick-Carry-Drop trajectory of 2-Part Workpiece in World (mm).' newline ...
    'p = params_FFA();' newline ...
    '[px_mm, py_mm, pz_mm] = workpiece_3d_pose_FFA(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, pick_drop_s, p);' newline ...
    'end']);
phWPF = get_param(wpFcn, 'PortHandles');
add_line(plantSub, get_param(clkPay, 'PortHandles').Outport(1), phWPF.Inport(1), 'autorouting', 'on');
add_line(plantSub, get_param(fWP, 'PortHandles').Outport(1),    phWPF.Inport(2), 'autorouting', 'on');
add_line(plantSub, get_param(fDur, 'PortHandles').Outport(1),   phWPF.Inport(3), 'autorouting', 'on');
add_line(plantSub, get_param(fHld, 'PortHandles').Outport(1),   phWPF.Inport(4), 'autorouting', 'on');
add_line(plantSub, get_param(fMod, 'PortHandles').Outport(1),   phWPF.Inport(5), 'autorouting', 'on');
add_line(plantSub, get_param(frmTimes, 'PortHandles').Outport(1), phWPF.Inport(6), 'autorouting', 'on');

busPP  = [plantSub '/Bus_Piece_Pose']; gotoPP = [plantSub '/Goto_piece_pose'];
add_block('simulink/Signal Routing/Bus Creator', busPP, 'Position', [2050, 560, 2055, 620], 'Inputs', '3');
add_block('simulink/Signal Routing/Goto', gotoPP, 'Position', [2095, 580, 2180, 600], 'GotoTag', 'piece_pose', 'TagVisibility', 'global', 'ShowName', 'off');
ppNames = {'px_mm', 'py_mm', 'pz_mm'}; phBusPP = get_param(busPP, 'PortHandles');
for k = 1:3
    ln = add_line(plantSub, phWPF.Outport(k), phBusPP.Inport(k), 'autorouting', 'on'); set_param(ln, 'Name', ppNames{k});
end
add_line(plantSub, phBusPP.Outport(1), get_param(gotoPP, 'PortHandles').Inport(1), 'autorouting', 'on');

slpsNames = {'SL_PS_Px', 'SL_PS_Py', 'SL_PS_Pz'};
for k = 1:3
    yP = 435 + (k - 1) * 40;
    sp = [plantSub '/' slpsNames{k}];
    add_block('nesl_utility/Simulink-PS Converter', sp, 'Position', [2075, yP, 2110, yP + 20], ...
        'Unit', 'mm', 'AffineConversion', 'off', 'FilteringAndDerivatives', 'filter', 'SimscapeFilterOrder', '2', 'InputFilterTimeConstant', '0.0005');
    add_line(plantSub, phWPF.Outport(k), get_param(sp, 'PortHandles').Inport(1), 'autorouting', 'on');
end
cjPath = [plantSub '/Cartesian_Joint_Piece'];
add_block('sm_lib/Joints/Cartesian Joint', cjPath, 'Position', [2160, 425, 2215, 540], ...
    'PxMotionActuationMode', 'InputMotion', 'PyMotionActuationMode', 'InputMotion', 'PzMotionActuationMode', 'InputMotion');
tfRotY = [plantSub '/Piece_RotY90_TF'];
add_block('sm_lib/Frames and Transforms/Rigid Transform', tfRotY, 'Position', [2255, 463, 2295, 503], ...
    'RotationMethod', 'StandardAxis', 'RotationStandardAxis', '+Y', 'RotationAngle', '90', 'RotationAngleUnits', 'deg', 'TranslationMethod', 'None');
wpSub = [plantSub '/Workpiece_2Part'];
add_block('simulink/Ports & Subsystems/Subsystem', wpSub, 'Position', [2335, 455, 2415, 511]);
delete_subsystem_contents(wpSub);
pmWP = [wpSub '/F'];
add_block('nesl_utility/Connection Port', pmWP, 'Position', [30, 80, 60, 94], 'Side', 'Left');
pfSolid = [wpSub '/PieceFinal_Solid'];
add_block('sm_lib/Body Elements/File Solid', pfSolid, 'Position', [170, 35, 220, 85], ...
    'ExtGeomFileName', 'PieceFinal_Default_sldprt.STEP', 'UnitType', 'FromFile', 'ExtGeomFileUnits', 'm', ...
    'InertiaType', 'PointMass', 'Mass', '0', 'GraphicVisPropType', 'SimpleVisualProperties', ...
    'GraphicDiffuseColor', 'params.piece_pastel_rgb', 'GraphicOpacity', '1.0', 'DoExposeReferenceFrame', 'on');
tfGn = [wpSub '/Geneh_Offset_TF'];
add_block('sm_lib/Frames and Transforms/Rigid Transform', tfGn, 'Position', [130, 125, 175, 165], ...
    'TranslationMethod', 'Cartesian', 'TranslationCartesianOffset', '[0 3.1 0]', 'TranslationCartesianOffsetUnits', 'mm', ...
    'RotationMethod', 'StandardAxis', 'RotationStandardAxis', '+Y', 'RotationAngle', '33.2932759', 'RotationAngleUnits', 'deg');
gnSolid = [wpSub '/Geneh_Solid'];
add_block('sm_lib/Body Elements/File Solid', gnSolid, 'Position', [240, 120, 290, 170], ...
    'ExtGeomFileName', 'Geneh_Default_sldprt.STEP', 'UnitType', 'FromFile', 'ExtGeomFileUnits', 'm', ...
    'InertiaType', 'PointMass', 'Mass', '0', 'GraphicVisPropType', 'SimpleVisualProperties', ...
    'GraphicDiffuseColor', 'params.geneh_metal_rgb', 'GraphicOpacity', '1.0', 'DoExposeReferenceFrame', 'on');
phPMWP = get_param(pmWP, 'PortHandles');
add_line(wpSub, phPMWP.RConn(1), get_param(pfSolid, 'PortHandles').RConn(1), 'autorouting', 'on');
add_line(wpSub, phPMWP.RConn(1), get_param(tfGn, 'PortHandles').LConn(1), 'autorouting', 'on');
add_line(wpSub, get_param(tfGn, 'PortHandles').RConn(1), get_param(gnSolid, 'PortHandles').RConn(1), 'autorouting', 'on');

phW = get_param([plantSub '/World'], 'PortHandles'); phCJ = get_param(cjPath, 'PortHandles');
add_line(plantSub, phW.RConn(1), phCJ.LConn(1), 'autorouting', 'on');
for k = 1:3, add_line(plantSub, get_param([plantSub '/' slpsNames{k}], 'PortHandles').RConn(1), phCJ.LConn(k + 1), 'autorouting', 'on'); end
add_line(plantSub, phCJ.RConn(1), get_param(tfRotY, 'PortHandles').LConn(1), 'autorouting', 'on');
add_line(plantSub, get_param(tfRotY, 'PortHandles').RConn(1), get_param(wpSub, 'PortHandles').LConn(1), 'autorouting', 'on');

% Dual 8x12 (40x40 mm) Ground Grid directly below the 2040 rail (Y = -37.3468 mm)
ggSub = [plantSub '/Ground_Grid_8x12'];
add_block('simulink/Ports & Subsystems/Subsystem', ggSub, 'Position', [2335, 560, 2415, 620]);
delete_subsystem_contents(ggSub);
pmGG = [ggSub '/W'];
add_block('nesl_utility/Connection Port', pmGG, 'Position', [30, 140, 60, 154], 'Side', 'Left');
tfSlab = [ggSub '/Slab_TF'];
add_block('sm_lib/Frames and Transforms/Rigid Transform', tfSlab, 'Position', [130, 35, 175, 75], ...
    'RotationMethod', 'None', 'TranslationMethod', 'Cartesian', ...
    'TranslationCartesianOffset', '[7.132084443180, -39.346756249633, 492.543595803850]', 'TranslationCartesianOffsetUnits', 'mm');
slabBlk = [ggSub '/Ground_Slab'];
add_block('sm_lib/Body Elements/Brick Solid', slabBlk, 'Position', [240, 30, 290, 80], ...
    'BrickDimensions', '[660 4 1000]', 'BrickDimensionsUnits', 'mm', ...
    'InertiaType', 'PointMass', 'Mass', '0', 'GraphicVisPropType', 'SimpleVisualProperties', ...
    'GraphicDiffuseColor', '[0.88 0.90 0.92]', 'GraphicOpacity', '1.0', 'DoExposeReferenceFrame', 'on');
phPMGG = get_param(pmGG, 'PortHandles');
add_line(ggSub, phPMGG.RConn(1), get_param(tfSlab, 'PortHandles').LConn(1), 'autorouting', 'on');
add_line(ggSub, get_param(tfSlab, 'PortHandles').RConn(1), get_param(slabBlk, 'PortHandles').RConn(1), 'autorouting', 'on');

stlSpecs = { ...
    'Tiles_Even_Solid', 'Ground_Tiles_Even.stl', '[0.96 0.97 0.98]', [180, 110, 230, 155]; ...
    'Tiles_Odd_Solid',  'Ground_Tiles_Odd.stl',  '[0.85 0.88 0.90]', [180, 175, 230, 220]; ...
    'Grid_Lines_Solid', 'Ground_Grid_Lines.stl', '[0.25 0.28 0.32]', [180, 240, 230, 285]};
for k = 1:3
    sBlk = [ggSub '/' stlSpecs{k,1}];
    add_block('sm_lib/Body Elements/File Solid', sBlk, 'Position', stlSpecs{k,4}, ...
        'ExtGeomFileName', stlSpecs{k,2}, 'UnitType', 'Custom', 'ExtGeomFileUnits', 'mm', ...
        'InertiaType', 'PointMass', 'Mass', '0', 'GraphicVisPropType', 'SimpleVisualProperties', ...
        'GraphicDiffuseColor', stlSpecs{k,3}, 'GraphicOpacity', '1.0', 'DoExposeReferenceFrame', 'on');
    add_line(ggSub, phPMGG.RConn(1), get_param(sBlk, 'PortHandles').RConn(1), 'autorouting', 'on');
end
add_line(plantSub, phW.RConn(1), get_param(ggSub, 'PortHandles').LConn(1), 'autorouting', 'on');

%% 3. Build `Trajectory_Planner` Subsystem
tpSub = [mdlName '/Trajectory_Planner'];
add_block('simulink/Ports & Subsystems/Subsystem', tpSub);
delete_subsystem_contents(tpSub);

add_block('simulink/Sources/In1', [tpSub '/t'],                'Position', [45,  96,  75, 114]);
add_block('simulink/Sources/In1', [tpSub '/waypoints_xyz_mm'], 'Position', [45, 131,  75, 149], 'Port', '2');
add_block('simulink/Sources/In1', [tpSub '/seg_durations'],    'Position', [45, 166,  75, 184], 'Port', '3');
add_block('simulink/Sources/In1', [tpSub '/t_start_hold'],     'Position', [45, 201,  75, 219], 'Port', '4');

tpFromSpecs = { ...
    'From_interp_mode', [25, 236, 110, 254], 'interp_mode'; ...
    'From_use_grid',    [25, 271, 110, 289], 'use_grid_coords'; ...
    'From_pick_grid',   [25, 306, 110, 324], 'pick_grid_coord'; ...
    'From_place_grid',  [25, 341, 110, 359], 'place_grid_coord'};
for k = 1:4
    add_block('simulink/Signal Routing/From', [tpSub '/' tpFromSpecs{k,1}], ...
        'Position', tpFromSpecs{k,2}, 'GotoTag', tpFromSpecs{k,3}, 'ShowName', 'off');
end

mfPlan = [tpSub '/planner_quintic'];
add_block('simulink/User-Defined Functions/MATLAB Function', mfPlan, ...
    'Position', [145, 88, 330, 368]);
set_emf_script(mdlName, mfPlan, [ ...
    'function [X_mm, Y_mm, Z_mm, z_rail_mm, q_cmd, dq_cmd, ddq_cmd, wp_active_xyz, seg_dur_active, pick_drop_active] = planner_quintic(t, waypoints_xyz_mm, seg_durations, t_start_hold, interp_mode, use_grid_coords, pick_grid_coord, place_grid_coord, pick_drop_in)' newline ...
    '% Joint-space (0) or Task-space straight-line (1) quintic planner in mm.' newline ...
    '% When use_grid_coords ~= 0, automatically computes all 8 waypoints, distance-scaled' newline ...
    '% segment durations, and synchronized [t_pick, t_release] from [side, row, col].' newline ...
    'p = params_FFA();' newline ...
    'seg_dur_active   = zeros(1, 7);' newline ...
    'pick_drop_active = zeros(1, 2);' newline ...
    'if use_grid_coords ~= 0' newline ...
    '    wp_active_xyz = grid_to_waypoints_FFA(pick_grid_coord, place_grid_coord, p, t_start_hold);' newline ...
    '    [seg_tmp, pd_tmp, ~] = compute_segment_durations_FFA(wp_active_xyz, t_start_hold, p);' newline ...
    '    for k = 1:7, seg_dur_active(k) = seg_tmp(k); end' newline ...
    '    pick_drop_active(1) = pd_tmp(1);' newline ...
    '    pick_drop_active(2) = pd_tmp(2);' newline ...
    'else' newline ...
    '    wp_active_xyz = waypoints_xyz_mm;' newline ...
    '    for k = 1:7, seg_dur_active(k) = seg_durations(k); end' newline ...
    '    pick_drop_active(1) = pick_drop_in(1);' newline ...
    '    pick_drop_active(2) = pick_drop_in(2);' newline ...
    'end' newline ...
    '[X_mm, Y_mm, Z_mm, z_rail_mm, q_cmd, dq_cmd, ddq_cmd] = plan_trajectory_FFA(t, wp_active_xyz, seg_dur_active, t_start_hold, interp_mode, p);' newline ...
    'end']);

busTP = [tpSub '/Bus_Traj_Cmd'];
add_block('simulink/Signal Routing/Bus Creator', busTP, ...
    'Position', [415, 88, 420, 326], 'Inputs', '7');
outTP = [tpSub '/traj_cmd'];
add_block('simulink/Sinks/Out1', outTP, 'Position', [460, 198, 490, 216]);

phPlan = get_param(mfPlan, 'PortHandles');
tpInSrcs = {[tpSub '/t'], [tpSub '/waypoints_xyz_mm'], [tpSub '/seg_durations'], [tpSub '/t_start_hold'], ...
    [tpSub '/From_interp_mode'], [tpSub '/From_use_grid'], [tpSub '/From_pick_grid'], [tpSub '/From_place_grid']};
for k = 1:8
    add_line(tpSub, get_param(tpInSrcs{k}, 'PortHandles').Outport(1), ...
        phPlan.Inport(k), 'autorouting', 'on');
end
tpSigNames = {'X_mm', 'Y_mm', 'Z_mm', 'z_rail_mm', 'q_cmd', 'dq_cmd', 'ddq_cmd'};
phBusTP = get_param(busTP, 'PortHandles');
for k = 1:7
    ln = add_line(tpSub, phPlan.Outport(k), phBusTP.Inport(k), 'autorouting', 'on');
    set_param(ln, 'Name', tpSigNames{k});
end
add_line(tpSub, phBusTP.Outport(1), get_param(outTP, 'PortHandles').Inport(1), 'autorouting', 'on');

gWP_tp = [tpSub '/Goto_wp_xyz'];
add_block('simulink/Signal Routing/Goto', gWP_tp, 'Position', [395, 344, 485, 362], ...
    'GotoTag', 'wp_xyz_mm', 'TagVisibility', 'global', 'ShowName', 'off');
add_line(tpSub, phPlan.Outport(8), get_param(gWP_tp, 'PortHandles').Inport(1), 'autorouting', 'on');

tpGotos = {'Goto_seg_dur', [tpSub '/seg_durations'], [145, 395, 235, 413], 'seg_dur_s'; ...
           'Goto_t_hold',  [tpSub '/t_start_hold'],  [145, 425, 235, 443], 't_hold_s'};
for k = 1:2
    gPath = [tpSub '/' tpGotos{k,1}];
    add_block('simulink/Signal Routing/Goto', gPath, 'Position', tpGotos{k,3}, 'GotoTag', tpGotos{k,4}, 'TagVisibility', 'global', 'ShowName', 'off');
    add_line(tpSub, get_param(tpGotos{k,2}, 'PortHandles').Outport(1), get_param(gPath, 'PortHandles').Inport(1), 'autorouting', 'on');
end

%% 4. Build `IK_and_Limit_Guard` Subsystem
ikSub = [mdlName '/IK_and_Limit_Guard'];
add_block('simulink/Ports & Subsystems/Subsystem', ikSub);
delete_subsystem_contents(ikSub);

inIK = [ikSub '/traj_cmd'];
add_block('simulink/Sources/In1', inIK, 'Position', [40, 151, 70, 169]);
bsIK = [ikSub '/Bus_Selector_Traj'];
add_block('simulink/Signal Routing/Bus Selector', bsIK, ...
    'Position', [130, 95, 140, 225], ...
    'OutputSignals', 'X_mm,Y_mm,Z_mm,z_rail_mm');

mfIK = [ikSub '/ik_and_limit_guard'];
add_block('simulink/User-Defined Functions/MATLAB Function', mfIK, ...
    'Position', [220, 95, 410, 225]);
set_emf_script(mdlName, mfIK, [ ...
    'function [z_rail_mm, q0_deg, q5_deg, q7_deg, valid_flag] = ik_and_limit_guard(X_mm, Y_mm, Z_mm, z_rail_in_mm)' newline ...
    '% Inverse kinematics + standalone bounds + coupled (q5 - q7) limit guard (mm, deg).' newline ...
    'p = params_FFA();' newline ...
    '[zr, ~, ~, ~, q0_raw, q5_raw, q7_raw, ik_ok] = IK(X_mm, Y_mm, Z_mm, z_rail_in_mm, p);' newline ...
    'z_rail_mm = min(max(zr, p.z_rail_min), p.z_rail_max);' newline ...
    'q0_deg    = min(max(q0_raw, p.q0_min), p.q0_max);' newline ...
    'q5_deg    = min(max(q5_raw, p.q5_min), p.q5_max);' newline ...
    'q7_deg    = min(max(q7_raw, p.q7_min), p.q7_max);' newline ...
    'sep = q5_deg - q7_deg;' newline ...
    'sep_ok = true;' newline ...
    'if sep < p.sep_min' newline ...
    '    sep_ok = false;' newline ...
    '    q7_deg = max(q5_deg - p.sep_min, p.q7_min);' newline ...
    'elseif sep > p.sep_max' newline ...
    '    sep_ok = false;' newline ...
    '    q7_deg = min(q5_deg - p.sep_max, p.q7_max);' newline ...
    'end' newline ...
    'valid_flag = double(ik_ok && sep_ok && (abs(z_rail_mm - zr) < 1e-6) && (abs(q0_deg - q0_raw) < 1e-6) && (abs(q5_deg - q5_raw) < 1e-6) && (abs(q7_deg - q7_raw) < 1e-6));' newline ...
    'end']);

add_line(ikSub, get_param(inIK, 'PortHandles').Outport(1), ...
    get_param(bsIK, 'PortHandles').Inport(1), 'autorouting', 'on');
phBS = get_param(bsIK, 'PortHandles');
phMF = get_param(mfIK, 'PortHandles');
for k = 1:4
    add_line(ikSub, phBS.Outport(k), phMF.Inport(k), 'autorouting', 'on');
end

ikOutNames = {'z_rail_mm', 'q0_deg', 'q5_deg', 'q7_deg', 'valid_flag'};
for k = 1:5
    yPos = 96 + (k - 1) * 28;
    oPath = [ikSub '/' ikOutNames{k}];
    add_block('simulink/Sinks/Out1', oPath, 'Position', [500, yPos, 530, yPos + 18]);
    add_line(ikSub, phMF.Outport(k), get_param(oPath, 'PortHandles').Inport(1), 'autorouting', 'on');
end

%% 5. Build `Logging_and_Scopes` Subsystem
logSub = [mdlName '/Logging_and_Scopes'];
add_block('simulink/Ports & Subsystems/Subsystem', logSub);
delete_subsystem_contents(logSub);

% Inputs: ee_pose, joint_states, joint_efforts + internal From [traj_cmd], From [valid_flag]
inEE_L = [logSub '/ee_pose'];
inJS_L = [logSub '/joint_states'];
inJE_L = [logSub '/joint_efforts'];
add_block('simulink/Sources/In1', inEE_L, 'Position', [40, 120, 70, 138]);
add_block('simulink/Sources/In1', inJS_L, 'Position', [40, 340, 70, 358]);
add_block('simulink/Sources/In1', inJE_L, 'Position', [40, 520, 70, 538]);

fromTraj = [logSub '/From_traj_cmd'];
add_block('simulink/Signal Routing/From', fromTraj, ...
    'Position', [40, 220, 110, 240], 'GotoTag', 'traj_cmd');
fromVal = [logSub '/From_valid_flag'];
add_block('simulink/Signal Routing/From', fromVal, ...
    'Position', [40, 620, 110, 640], 'GotoTag', 'valid_flag');

% To Workspace blocks (placed neatly in a dedicated column at x=500..595)
twsSpecs = {
    'ToWks_ee_pose',      'ee_pose',       [500, 250, 595, 278], inEE_L;
    'ToWks_traj_cmd',     'traj_cmd_log',  [500, 295, 595, 323], fromTraj;
    'ToWks_joint_states', 'joint_states',  [500, 470, 595, 498], inJS_L;
    'ToWks_joint_efforts','joint_efforts', [500, 620, 595, 648], inJE_L
};
for k = 1:size(twsSpecs, 1)
    twsPath = [logSub '/' twsSpecs{k, 1}];
    add_block('simulink/Sinks/To Workspace', twsPath, ...
        'Position', twsSpecs{k, 3}, ...
        'VariableName', twsSpecs{k, 2}, ...
        'SaveFormat', 'Timeseries');
    add_line(logSub, get_param(twsSpecs{k, 4}, 'PortHandles').Outport(1), ...
        get_param(twsPath, 'PortHandles').Inport(1), 'autorouting', 'on');
end

% Bus Selectors for Scopes & Live Displays
bsEE_L = [logSub '/BS_EE_Pose'];
add_block('simulink/Signal Routing/Bus Selector', bsEE_L, ...
    'Position', [180, 105, 190, 175], 'OutputSignals', 'x_mm,y_mm,z_mm,q_tilt_deg');
add_line(logSub, get_param(inEE_L, 'PortHandles').Outport(1), ...
    get_param(bsEE_L, 'PortHandles').Inport(1), 'autorouting', 'on');

bsTC_L = [logSub '/BS_Traj_XYZ'];
add_block('simulink/Signal Routing/Bus Selector', bsTC_L, ...
    'Position', [180, 210, 190, 270], 'OutputSignals', 'X_mm,Y_mm,Z_mm');
add_line(logSub, get_param(fromTraj, 'PortHandles').Outport(1), ...
    get_param(bsTC_L, 'PortHandles').Inport(1), 'autorouting', 'on');

bsJS_L = [logSub '/BS_Joint_States'];
add_block('simulink/Signal Routing/Bus Selector', bsJS_L, ...
    'Position', [180, 330, 190, 440], ...
    'OutputSignals', 'z_rail_mm,q0_deg,q5_deg,q7_deg,v_rail_mms,w0_degs,w5_degs,w7_degs');
add_line(logSub, get_param(inJS_L, 'PortHandles').Outport(1), ...
    get_param(bsJS_L, 'PortHandles').Inport(1), 'autorouting', 'on');

bsJE_L = [logSub '/BS_Joint_Efforts'];
add_block('simulink/Signal Routing/Bus Selector', bsJE_L, ...
    'Position', [180, 510, 190, 590], 'OutputSignals', 'f_rail_N,t0_Nmm,t5_Nmm,t7_Nmm');
add_line(logSub, get_param(inJE_L, 'PortHandles').Outport(1), ...
    get_param(bsJE_L, 'PortHandles').Inport(1), 'autorouting', 'on');

% Muxes for Scope_Cartesian (4 channels: X_cmd vs X, Y_cmd vs Y, Z_cmd vs Z, q_tilt)
muxX = [logSub '/Mux_X']; add_block('simulink/Signal Routing/Mux', muxX, 'Position', [280, 110, 285, 134], 'Inputs', '2');
muxY = [logSub '/Mux_Y']; add_block('simulink/Signal Routing/Mux', muxY, 'Position', [280, 145, 285, 169], 'Inputs', '2');
muxZ = [logSub '/Mux_Z']; add_block('simulink/Signal Routing/Mux', muxZ, 'Position', [280, 180, 285, 204], 'Inputs', '2');

phBSEE = get_param(bsEE_L, 'PortHandles');
phBSTC = get_param(bsTC_L, 'PortHandles');
add_line(logSub, phBSTC.Outport(1), get_param(muxX, 'PortHandles').Inport(1), 'autorouting', 'on');
add_line(logSub, phBSEE.Outport(1), get_param(muxX, 'PortHandles').Inport(2), 'autorouting', 'on');
add_line(logSub, phBSTC.Outport(2), get_param(muxY, 'PortHandles').Inport(1), 'autorouting', 'on');
add_line(logSub, phBSEE.Outport(2), get_param(muxY, 'PortHandles').Inport(2), 'autorouting', 'on');
add_line(logSub, phBSTC.Outport(3), get_param(muxZ, 'PortHandles').Inport(1), 'autorouting', 'on');
add_line(logSub, phBSEE.Outport(3), get_param(muxZ, 'PortHandles').Inport(2), 'autorouting', 'on');

scCart = [logSub '/Scope_Cartesian'];
add_block('simulink/Sinks/Scope', scCart, 'Position', [360, 115, 410, 235]);
set_param(scCart, 'NumInputPorts', '4');
configure_scope_safe(scCart, 'Cartesian Tracking & Tilt');
phScCart = get_param(scCart, 'PortHandles');
add_line(logSub, get_param(muxX, 'PortHandles').Outport(1), phScCart.Inport(1), 'autorouting', 'on');
add_line(logSub, get_param(muxY, 'PortHandles').Outport(1), phScCart.Inport(2), 'autorouting', 'on');
add_line(logSub, get_param(muxZ, 'PortHandles').Outport(1), phScCart.Inport(3), 'autorouting', 'on');
add_line(logSub, phBSEE.Outport(4), phScCart.Inport(4), 'autorouting', 'on');

% Scope_Joint_States (2 ports: positions mux + velocities mux)
muxPos = [logSub '/Mux_Pos']; add_block('simulink/Signal Routing/Mux', muxPos, 'Position', [280, 325, 285, 385], 'Inputs', '4');
muxVel = [logSub '/Mux_Vel']; add_block('simulink/Signal Routing/Mux', muxVel, 'Position', [280, 395, 285, 455], 'Inputs', '4');
phBSJS = get_param(bsJS_L, 'PortHandles');
for k = 1:4
    add_line(logSub, phBSJS.Outport(k),     get_param(muxPos, 'PortHandles').Inport(k), 'autorouting', 'on');
    add_line(logSub, phBSJS.Outport(k + 4), get_param(muxVel, 'PortHandles').Inport(k), 'autorouting', 'on');
end
scJS = [logSub '/Scope_Joint_States'];
add_block('simulink/Sinks/Scope', scJS, 'Position', [360, 340, 410, 440]);
set_param(scJS, 'NumInputPorts', '2');
configure_scope_safe(scJS, 'Joint Positions & Velocities');
phScJS = get_param(scJS, 'PortHandles');
add_line(logSub, get_param(muxPos, 'PortHandles').Outport(1), phScJS.Inport(1), 'autorouting', 'on');
add_line(logSub, get_param(muxVel, 'PortHandles').Outport(1), phScJS.Inport(2), 'autorouting', 'on');

% Scope_Joint_Efforts (4 ports: f_rail, t0, t5, t7)
scJE = [logSub '/Scope_Joint_Efforts'];
add_block('simulink/Sinks/Scope', scJE, 'Position', [360, 505, 410, 595]);
set_param(scJE, 'NumInputPorts', '4');
configure_scope_safe(scJE, 'Joint Actuation Forces & Torques');
phBSJE = get_param(bsJE_L, 'PortHandles');
phScJE = get_param(scJE, 'PortHandles');
for k = 1:4
    add_line(logSub, phBSJE.Outport(k), phScJE.Inport(k), 'autorouting', 'on');
end

% Live Display blocks
dispNames = {'Display_X_mm', 'Display_Y_mm', 'Display_Z_mm', 'Display_q_tilt_deg'};
for k = 1:4
    yPos = 80 + (k - 1) * 42;
    dPath = [logSub '/' dispNames{k}];
    add_block('simulink/Sinks/Display', dPath, 'Position', [490, yPos, 585, yPos + 28]);
    add_line(logSub, phBSEE.Outport(k), get_param(dPath, 'PortHandles').Inport(1), 'autorouting', 'on');
end
dVal = [logSub '/Display_Valid'];
add_block('simulink/Sinks/Display', dVal, 'Position', [490, 670, 585, 698]);
add_line(logSub, get_param(fromVal, 'PortHandles').Outport(1), ...
    get_param(dVal, 'PortHandles').Inport(1), 'autorouting', 'on');

frmPS = [logSub '/From_payload_state'];
twsPS = [logSub '/ToWks_payload_state'];
add_block('simulink/Signal Routing/From', frmPS, ...
    'Position', [40, 735, 140, 755], 'GotoTag', 'payload_state', 'ShowName', 'off');
add_block('simulink/Sinks/To Workspace', twsPS, ...
    'Position', [500, 731, 605, 759], 'VariableName', 'payload_state', 'SaveFormat', 'Timeseries');
add_line(logSub, get_param(frmPS, 'PortHandles').Outport(1), ...
    get_param(twsPS, 'PortHandles').Inport(1), 'autorouting', 'on');

frmPP = [logSub '/From_piece_pose'];
twsPP = [logSub '/ToWks_piece_pose'];
add_block('simulink/Signal Routing/From', frmPP, ...
    'Position', [40, 785, 140, 805], 'GotoTag', 'piece_pose', 'ShowName', 'off');
add_block('simulink/Sinks/To Workspace', twsPP, ...
    'Position', [500, 781, 605, 809], 'VariableName', 'piece_pose', 'SaveFormat', 'Timeseries');
add_line(logSub, get_param(frmPP, 'PortHandles').Outport(1), ...
    get_param(twsPP, 'PortHandles').Inport(1), 'autorouting', 'on');

%% 6. Wire Top-Level Left-to-Right Signal Flow (Zero Crossing Lines)
clkPath = [mdlName '/Clock'];
add_block('simulink/Sources/Clock', clkPath, 'Position', [64, 140, 86, 160], ...
    'BlockRotation', '270', 'BlockMirror', 'on', 'NameLocation', 'left');

wpValStr = mat2str(params.waypoints_xyz);
durValStr = mat2str(params.seg_durations);
holdValStr = num2str(params.t_start_hold, '%.6g');

cWP = [mdlName '/Waypoints_XYZ_mm'];
add_block('simulink/Sources/Constant', cWP, 'Position', [-95, 214, 30, 236], ...
    'Value', wpValStr, 'OutDataTypeStr', 'double');
cDur = [mdlName '/Seg_Durations_s'];
add_block('simulink/Sources/Constant', cDur, 'Position', [-95, 260, 30, 290], ...
    'Value', durValStr, 'OutDataTypeStr', 'double');
cHold = [mdlName '/Start_Hold_s'];
add_block('simulink/Sources/Constant', cHold, 'Position', [-95, 310, 30, 340], ...
    'Value', holdValStr, 'OutDataTypeStr', 'double');

cMode = [mdlName '/Interp_Mode'];
add_block('simulink/Sources/Constant', cMode, 'Position', [-95, 360, 30, 390], ...
    'Value', num2str(params.interp_mode_default), 'OutDataTypeStr', 'double');
gMode = [mdlName '/Goto_interp_mode'];
add_block('simulink/Signal Routing/Goto', gMode, 'Position', [55, 365, 115, 385], ...
    'GotoTag', 'interp_mode', 'TagVisibility', 'global', 'ShowName', 'off');
add_line(mdlName, get_param(cMode, 'PortHandles').Outport(1), get_param(gMode, 'PortHandles').Inport(1), 'autorouting', 'on');

cMass = [mdlName '/Payload_Mass_g'];
add_block('simulink/Sources/Constant', cMass, 'Position', [-95, 410, 30, 440], ...
    'Value', num2str(params.payload_mass_nom_g, '%.6g'), 'OutDataTypeStr', 'double');
gMass = [mdlName '/Goto_payload_g'];
add_block('simulink/Signal Routing/Goto', gMass, 'Position', [55, 415, 115, 435], ...
    'GotoTag', 'payload_mass_g', 'TagVisibility', 'global', 'ShowName', 'off');
add_line(mdlName, get_param(cMass, 'PortHandles').Outport(1), get_param(gMass, 'PortHandles').Inport(1), 'autorouting', 'on');

cPD = [mdlName '/Pick_Release_s'];
add_block('simulink/Sources/Constant', cPD, 'Position', [-95, 460, 30, 490], ...
    'Value', mat2str(params.pick_drop_times_s), 'OutDataTypeStr', 'double');
gPD = [mdlName '/Goto_pick_drop'];
add_block('simulink/Signal Routing/Goto', gPD, 'Position', [55, 465, 135, 485], ...
    'GotoTag', 'pick_drop_s', 'TagVisibility', 'global', 'ShowName', 'off');
add_line(mdlName, get_param(cPD, 'PortHandles').Outport(1), get_param(gPD, 'PortHandles').Inport(1), 'autorouting', 'on');

cUGrid = [mdlName '/Use_Grid_Coords'];
add_block('simulink/Sources/Constant', cUGrid, 'Position', [-95, 510, 30, 540], ...
    'Value', num2str(params.use_grid_coords_default), 'OutDataTypeStr', 'double');
gUGrid = [mdlName '/Goto_use_grid'];
add_block('simulink/Signal Routing/Goto', gUGrid, 'Position', [55, 515, 155, 535], ...
    'GotoTag', 'use_grid_coords', 'TagVisibility', 'global', 'ShowName', 'off');
add_line(mdlName, get_param(cUGrid, 'PortHandles').Outport(1), get_param(gUGrid, 'PortHandles').Inport(1), 'autorouting', 'on');

cPkG = [mdlName '/Pick_Grid_Coord'];
add_block('simulink/Sources/Constant', cPkG, 'Position', [-95, 560, 30, 590], ...
    'Value', mat2str(params.pick_grid_default), 'OutDataTypeStr', 'double');
gPkG = [mdlName '/Goto_pick_grid'];
add_block('simulink/Signal Routing/Goto', gPkG, 'Position', [55, 565, 155, 585], ...
    'GotoTag', 'pick_grid_coord', 'TagVisibility', 'global', 'ShowName', 'off');
add_line(mdlName, get_param(cPkG, 'PortHandles').Outport(1), get_param(gPkG, 'PortHandles').Inport(1), 'autorouting', 'on');

cPlG = [mdlName '/Place_Grid_Coord'];
add_block('simulink/Sources/Constant', cPlG, 'Position', [-95, 610, 30, 640], ...
    'Value', mat2str(params.place_grid_default), 'OutDataTypeStr', 'double');
gPlG = [mdlName '/Goto_place_grid'];
add_block('simulink/Signal Routing/Goto', gPlG, 'Position', [55, 615, 155, 635], ...
    'GotoTag', 'place_grid_coord', 'TagVisibility', 'global', 'ShowName', 'off');
add_line(mdlName, get_param(cPlG, 'PortHandles').Outport(1), get_param(gPlG, 'PortHandles').Inport(1), 'autorouting', 'on');

set_param(tpSub,    'Position', [130, 153, 285, 347]);
set_param(ikSub,    'Position', [390, 153, 545, 347]);
set_param(plantSub, 'Position', [680, 152, 885, 308]);
set_param(logSub,   'Position', [970, 154, 1195, 306]);

gotoTraj = [mdlName '/Goto_traj_cmd'];
add_block('simulink/Signal Routing/Goto', gotoTraj, ...
    'Position', [313, 200, 357, 220], 'BlockRotation', '270', ...
    'ShowName', 'off', 'GotoTag', 'traj_cmd', 'TagVisibility', 'global');
gotoVal = [mdlName '/Goto_valid_flag'];
add_block('simulink/Signal Routing/Goto', gotoVal, ...
    'Position', [594, 345, 646, 370], 'BlockRotation', '270', ...
    'BlockMirror', 'on', 'ShowName', 'off', 'GotoTag', 'valid_flag', 'TagVisibility', 'global');

phClk   = get_param(clkPath,  'PortHandles');
phWP    = get_param(cWP,      'PortHandles');
phDur   = get_param(cDur,     'PortHandles');
phHold  = get_param(cHold,    'PortHandles');
phTP    = get_param(tpSub,    'PortHandles');
phIK    = get_param(ikSub,    'PortHandles');
phPlant = get_param(plantSub, 'PortHandles');
phLog   = get_param(logSub,   'PortHandles');

add_line(mdlName, phClk.Outport(1),  phTP.Inport(1), 'autorouting', 'on');
add_line(mdlName, phWP.Outport(1),   phTP.Inport(2), 'autorouting', 'on');
add_line(mdlName, phDur.Outport(1),  phTP.Inport(3), 'autorouting', 'on');
add_line(mdlName, phHold.Outport(1), phTP.Inport(4), 'autorouting', 'on');
add_line(mdlName, phTP.Outport(1),   phIK.Inport(1), 'autorouting', 'on');
add_line(mdlName, phTP.Outport(1),   get_param(gotoTraj, 'PortHandles').Inport(1), 'autorouting', 'on');

for k = 1:4
    add_line(mdlName, phIK.Outport(k), phPlant.Inport(k), 'autorouting', 'on');
end
add_line(mdlName, phIK.Outport(5), get_param(gotoVal, 'PortHandles').Inport(1), 'autorouting', 'on');

for k = 1:3
    add_line(mdlName, phPlant.Outport(k), phLog.Inport(k), 'autorouting', 'on');
end

set_param(mdlName, 'ZoomFactor', 'FitSystem');

%% 7. Structural & Overlap Checks Before Saving
scopesToCheck = {mdlName, tpSub, ikSub, logSub};
for s = 1:numel(scopesToCheck)
    sc = scopesToCheck{s};
    assert_no_overlaps(sc);
end
assert_no_unconnected(mdlName);

save_system(mdlName, tgtModel);
fprintf('Successfully built and verified %s\n', tgtModel);
end

%% Local Helper Functions
function delete_subsystem_contents(subPath)
lines = find_system(subPath, 'SearchDepth', 1, 'FindAll', 'on', 'Type', 'Line');
delete_line(lines);
blks = find_system(subPath, 'SearchDepth', 1, 'Type', 'Block');
blks = blks(~strcmp(blks, subPath));
for k = 1:numel(blks)
    delete_block(blks{k});
end
end

function set_emf_script(mdlName, blkPath, scriptText)
rt = sfroot();
m  = rt.find('-isa', 'Simulink.BlockDiagram', 'Name', mdlName);
ch = m.find('-isa', 'Stateflow.EMChart', 'Path', blkPath);
ch.Script = scriptText;
end

function configure_scope_safe(scopePath, titleStr)
% Safe ScopeConfiguration public-property configuration (no internal Simulink.scopes.* access)
sc = get_param(scopePath, 'ScopeConfiguration');
props = properties(sc);
if any(strcmp(props, 'Title'))
    sc.Title = titleStr;
end
if any(strcmp(props, 'OpenAtSimulationStart'))
    sc.OpenAtSimulationStart = false;
end
end

function assert_no_overlaps(scopePath)
b = find_system(scopePath, 'SearchDepth', 1, 'Type', 'Block');
b = b(~strcmp(b, scopePath));
p = cell2mat(get_param(b, 'Position'));
pad = 5;
for i = 1:numel(b)
    for j = i+1:numel(b)
        if all(p(i,1:2) - pad < p(j,3:4)) && all(p(j,1:2) < p(i,3:4) + pad)
            error('Overlap detected in %s between %s and %s', scopePath, b{i}, b{j});
        end
    end
end
end

function assert_no_unconnected(mdlName)
blks = find_system(mdlName, 'LookUnderMasks', 'all', 'Type', 'Block');
for i = 1:numel(blks)
    pc = get_param(blks{i}, 'PortConnectivity');
    for j = 1:numel(pc)
        if isempty(pc(j).SrcBlock) && isempty(pc(j).DstBlock)
            error('Unconnected port on block %s (port type %s)', blks{i}, pc(j).Type);
        end
    end
end
end
