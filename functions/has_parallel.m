function tf = has_parallel()
% has_parallel  True when the Parallel Computing Toolbox is installed and licensed.
%   Shared helper for the ASCENT functions: without it, they run serially.
%   The answer is cached for the session; 'clear has_parallel' checks again.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
persistent cached
if isempty(cached)
    cached = ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox');
end
tf = cached;
