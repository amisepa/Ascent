function nb = segment_bins(segLens, scales, off)
% segment_bins  Coarse-grained points at each scale, summed over segments that
%   are each cut separately into windows of s samples from their off-th sample
%   (off: scalar, or one per scale; default 1). With one segment of N samples:
%   floor((N - off + 1) ./ scales).
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
if nargin < 3 || isempty(off), off = 1; end
scales = scales(:).';
off = off(:).' + zeros(size(scales));
[u, ~, j] = unique(segLens(:));
c = accumarray(j, 1);
nb = sum(c .* max(0, floor((u - off + 1) ./ scales)), 1);
end
