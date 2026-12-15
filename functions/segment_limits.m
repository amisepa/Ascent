function [first, last] = segment_limits(N, breaks, keep)
% segment_limits  First and last sample of each continuous segment.
%   N: number of samples; breaks: first sample of each new segment (any order;
%   values outside 2..N are ignored). Without breaks: one segment, 1 to N.
%   keep (optional, logical 1 x N): samples to use; the others (e.g. missing
%   samples) are left out and end the segment they fall in.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
breaks = unique(round(double(breaks(:).')));
breaks = breaks(breaks >= 2 & breaks <= N);
first = [1 breaks];
last  = [breaks - 1, N];
if nargin > 2 && ~all(keep)
    edge = false(1, N); edge(first) = true;       % segment starts
    k = keep(:).';
    st = find(k & ([true ~k(1:end-1)] | edge));
    en = find(k & ([~k(2:end) true] | [edge(2:end) true]));
    first = st; last = en;
end
end
