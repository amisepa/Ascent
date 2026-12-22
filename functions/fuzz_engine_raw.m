function [fe, pm, pm1] = fuzz_engine_raw(signal, m, r, n_exp, tau, kernelType, doNormalize, blockSize, pdistMaxGB, modeType, breaks)
% fuzz_engine_raw  Low-level Fuzzy Entropy backend for a single series.
%
%   [fe, pm, pm1] = fuzz_engine_raw(signal, m, r, n_exp, tau, kernelType, ...
%                                   doNormalize, blockSize, pdistMaxGB, modeType)
%
% Inputs
%   signal      : numeric vector
%   m           : embedding dimension
%   r           : similarity bound
%   n_exp       : fuzzy exponent
%   tau         : embedding delay
%   kernelType  : 'exponential' or 'gaussian'
%   doNormalize : true/false, z-score signal before embedding
%   blockSize   : block size for exact blocked fallback
%   pdistMaxGB  : max temporary memory for pdist path
%   modeType    : 'local' | 'global'
%                 - local  : subtract row mean from each embedded vector
%                 - global : keep embedded vectors unchanged
%   breaks      : (optional) first sample of each new segment (epochs,
%                 boundaries). Templates then lie within one segment and
%                 non-finite samples end their segment; the templates of all
%                 segments are compared with each other (pooled over segments).
%
% Outputs
%   fe   : Fuzzy Entropy = log(pm / pm1)
%   pm   : mean fuzzy similarity for embedding dimension m
%   pm1  : mean fuzzy similarity for embedding dimension m+1
%
% Notes
%   • 'local' corresponds to the classical FuzEn-style local detrending of
%     each embedded vector before distance calculation.
%   • 'global' compares raw embedded vectors directly.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

if nargin < 8 || isempty(blockSize)
    blockSize = 2000;
end
if nargin < 9 || isempty(pdistMaxGB)
    pdistMaxGB = 2.0;
end
if nargin < 10 || isempty(modeType)
    modeType = 'local';
end
modeType = lower(modeType);
if nargin < 11, breaks = []; end

if ~isrow(signal)
    signal = signal(:).';
end

x = double(signal);
if isempty(breaks)
    x = x(isfinite(x));
end

if doNormalize
    sd = std(x, 0, 'omitnan');
    if ~isfinite(sd) || sd == 0
        x = zeros(size(x));
    else
        x = (x - mean(x, 'omitnan')) ./ sd;
    end
end

N = numel(x);
if isempty(breaks)
    sB  = (1:N - (m-1)*tau).';
    isA = sB <= N - m*tau;
else
    [f, l] = segment_limits(N, breaks, isfinite(x));
    [sB, isA] = template_starts(f, l, m, tau);
end
nVec_m  = numel(sB);
nVec_m1 = nnz(isA);

if nVec_m < 2 || nVec_m1 < 2
    fe  = NaN;
    pm  = NaN;
    pm1 = NaN;
    return
end

x   = x(:);                                % column: x(idx) then has the shape of idx
Xm  = x(sB + (0:m-1)*tau);
Xm1 = x(sB(isA) + (0:m)*tau);

switch modeType
    case 'local'
        Xm  = Xm  - mean(Xm,  2);
        Xm1 = Xm1 - mean(Xm1, 2);
    case 'global'
        % leave as-is
    otherwise
        error('fuzz_engine_raw:BadMode', 'Unknown modeType "%s".', modeType);
end

pm  = fuzzy_pairmean_cheby_exact(Xm,  r, n_exp, blockSize, pdistMaxGB, kernelType);
pm1 = fuzzy_pairmean_cheby_exact(Xm1, r, n_exp, blockSize, pdistMaxGB, kernelType);

if pm > 0 && pm1 > 0 && isfinite(pm) && isfinite(pm1)
    fe = log(pm / pm1);
else
    fe = NaN;
end
end

