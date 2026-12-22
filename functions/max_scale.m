function S = max_scale(segLens, minBins)
% max_scale  Largest scale that still gives at least minBins coarse-grained
%   points, segments cut separately (segment_bins). One segment of N samples:
%   floor(N / minBins).
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
minBins = max(1, minBins);
S = floor(sum(segLens) / minBins);
if isscalar(segLens) || S < 1, return, end
S = find(segment_bins(segLens, 1:S) >= minBins, 1, 'last');
if isempty(S), S = 0; end
end
