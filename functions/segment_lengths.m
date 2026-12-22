function len = segment_lengths(N, breaks)
% segment_lengths  Length of each continuous segment of N samples (breaks: the
%   first sample of each new segment). Without breaks: N.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
[f, l] = segment_limits(N, breaks);
len = l - f + 1;
end
