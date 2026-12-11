function build_param_model(force)
%BUILD_PARAM_MODEL  Configure closed_loop_p.slx: the parameterised closed loop.
%
%   closed_loop_p.slx is delivered with this folder, so nothing here needs
%   closed_loop.slx (the original model with globals, which is NOT part of this
%   copy).  The function only re-points the three S-function blocks at their
%   parameterised versions (Psim), takes StopTime from P_sim.T and adds the
%   trigger-flag output.  Running it on every call is therefore cheap and
%   idempotent, and it is what keeps one model and one parameter struct in use.
%
%   build_param_model(true)  reloads the model from disk first (use it after
%   editing the .slx by hand).

if nargin < 1, force = false; end
here = fileparts(mfilename('fullpath'));
root = here;                     % the model and the m-files share this folder
cd(root);
addpath(here);

src = 'closed_loop';             % only needed if closed_loop_p.slx is missing
dst = 'closed_loop_p';
dstfile = fullfile(root, [dst '.slx']);

if ~exist(dstfile, 'file')
    error(['build_param_model:missingModel', newline, ...
           '%s was not found in\n  %s\n', ...
           'closed_loop_p.slx is part of the delivery and should not be deleted. ', ...
           'Only if it really is absent is the source model %s.slx required.'], ...
          [dst '.slx'], root, src);
end

if force && bdIsLoaded(dst), close_system(dst, 0); end
load_system(dst);

set_param([dst '/Plant'], 'FunctionName', 'sfs_plant', ...
          'Parameters', 'Psim');
set_param([dst '/DOB'],   'FunctionName', 'sfs_dob', ...
          'Parameters', 'Psim');
set_param([dst '/ADP'],   'FunctionName', 'sfs_ac', ...
          'Parameters', 'Psim');
set_param(dst, 'StopTime', 'Psim.sim.T');

% The actor-critic block has an 18th output: the trigger flag.
set_param([dst '/OutputDemux'], 'Outputs', '[15 1 1 1]');
if isempty(find_system(dst, 'LookUnderMasks', 'all', 'Name', 'To Workspace5'))
    pos = get_param([dst '/OutputDemux'], 'Position');
    add_block('simulink/Sinks/To Workspace', [dst '/To Workspace5'], ...
              'VariableName', 'trig', 'SaveFormat', 'Array', ...
              'Position', pos + [320 60 400 90]);
    add_line(dst, 'OutputDemux/4', 'To Workspace5/1', 'autorouting', 'on');
end

save_system(dst);

blks = {'Plant', 'DOB', 'ADP'};
for i = 1:numel(blks)
    b = [dst '/' blks{i}];
    fprintf('  %-6s -> %-10s params "%s"\n', blks{i}, ...
            get_param(b, 'FunctionName'), get_param(b, 'Parameters'));
end
fprintf('built %s\n  StopTime = %s, OutputDemux = %s\n', dstfile, ...
        get_param(dst, 'StopTime'), get_param([dst '/OutputDemux'], 'Outputs'));
end
