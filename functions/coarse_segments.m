function [cg, cgBreaks] = coarse_segments(sig, s, coarseType, off, breaks)
% coarse_segments  Coarse-grain a series at scale s, segment by segment.
%   [cg, cgBreaks] = coarse_segments(sig, s, coarseType, off, breaks)
%   Each segment (limits from breaks, the first sample of each new segment) is
%   cut into windows of s samples from its off-th sample; windows never cross a
%   segment limit. cg: the coarse-grained segments, joined (row); cgBreaks: the
%   first point of each new segment in cg, for the entropy engines. Without
%   breaks: sig(off:end) in whole windows, as before.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
if nargin < 4 || isempty(off), off = 1; end
if nargin < 5, breaks = []; end
sig = sig(:).';
if isempty(breaks)
    x  = sig(off:end);
    L  = floor(numel(x) / s) * s;
    cg = coarsegrain(reshape(x(1:L), s, []), coarseType);
    cgBreaks = [];
    return
end
[f, l] = segment_limits(numel(sig), breaks);
parts = cell(1, numel(f));
n = zeros(1, numel(f));
for k = 1:numel(f)
    x = sig(f(k) + off - 1 : l(k));
    L = floor(numel(x) / s) * s;
    if L > 0
        parts{k} = coarsegrain(reshape(x(1:L), s, []), coarseType);
    else
        parts{k} = zeros(1, 0);
    end
    n(k) = L / s;
end
cg = [parts{:}];
cgBreaks = unique(cumsum(n(1:end-1)) + 1);
cgBreaks = cgBreaks(cgBreaks >= 2 & cgBreaks <= numel(cg));
end
