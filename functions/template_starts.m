function [sB, isA] = template_starts(first, last, m, tau)
% template_starts  Starts of the delay-embedding templates that lie within one
%   segment. first, last: first and last sample of each segment.
%   sB: starts of the templates of length m (column, segment by segment);
%   isA: those whose template of length m+1 also fits in their segment.
%   With one segment 1..N: sB = 1:N-(m-1)*tau and isA = sB <= N-m*tau.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
sB = cell(numel(first), 1);
isA = cell(numel(first), 1);
for k = 1:numel(first)
    s = (first(k):last(k) - (m-1)*tau).';
    sB{k} = s;
    isA{k} = s <= last(k) - m*tau;
end
sB = vertcat(sB{:}, zeros(0,1));
isA = vertcat(isA{:}, false(0,1));
end
