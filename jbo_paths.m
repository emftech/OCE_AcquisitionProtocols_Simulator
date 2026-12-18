function p = jbo_paths(key)
%JBO_PATHS  Locations used by the study scripts (JBO_Study/, Batch_Simulations/).
%   p = jbo_paths(key) returns:
%     'sim_results'  simulation outputs (default: Results/ of this repository)
%     'data'         root of the processed experimental data, laid out as
%                    "<data>/Experiments with SS-OCT 1300 nm (Twin OCT)/..." and
%                    "<data>/SD-OCT-1310nm/..." (needed only by the scripts that
%                    compare with or re-use experimental settings)
%     'experimental' clone of OCE_Experimental_Protocols (default: next to this repo)
%     'repo'         this repository
%   The first call adds the code folders of this repository and, if present, of
%   the experimental repository (estimators, SBM recovery) to the MATLAB path.
%   Set JBO_SIM_RESULTS, JBO_DATA or JBO_EXPERIMENTAL, or edit the placeholders.

root = fileparts(mfilename('fullpath'));
P.repo         = root;
P.sim_results  = envOr('JBO_SIM_RESULTS',  fullfile(root, 'Results'));
P.data         = envOr('JBO_DATA',         '<path/to/study/data>');
P.experimental = envOr('JBO_EXPERIMENTAL', fullfile(fileparts(root), 'OCE_Experimental_Protocols'));

persistent pathsAdded
if isempty(pathsAdded)
    for d = {fullfile(root,'Codes'), fullfile(root,'Batch_Simulations'), fullfile(root,'JBO_Study'), ...
             fullfile(P.experimental,'Codes'), fullfile(P.experimental,'Codes_SBM_Processing'), ...
             fullfile(P.experimental,'StudyB_SDOCT','Codes')}
        if isfolder(d{1}), addpath(genpath(d{1})); end
    end
    pathsAdded = true;
end

if nargin == 0, p = P; return; end
p = P.(key);
if startsWith(p, '<')
    error('jbo_paths:unset', 'Set %s (environment variable JBO_%s or edit jbo_paths.m).', key, upper(key));
end
end

function v = envOr(name, default)
v = getenv(name);
if isempty(v), v = default; end
end
