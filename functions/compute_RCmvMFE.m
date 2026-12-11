function [RCmvMFE, scales] = compute_RCmvMFE(data, varargin)
% compute_RCmvMFE  Refined Composite Multivariate Multiscale Fuzzy Entropy.
%
%   [RCmvMFE, scales] = compute_RCmvMFE(data, 'm', 2, 'r', 0.15, 'tau', 1, ...
%       'n', 2, 'coarsing', 'mean', 'num_scales', 15, ...
%       'Parallel', false, 'Progress', true, ...
%       'blockSize', 2000, 'pdistMaxGB', 2.0)
%
% Inputs:
%   data        : multichannel data [n_channels x n_samples] or EEGLAB struct
%   'm'         : scalar embedding dimension (default = 2)
%   'r'         : scalar threshold scaling factor sr (default = 0.15)
%   'tau'       : scalar time lag (default = 1)
%   'n'         : fuzzy exponent (default = 2)
%   'coarsing'  : 'mean' 'median' 'std' or 'var' (default = 'mean')
%   'num_scales': number of scales (default = 15)
%   'scales'    : explicit scale factors, e.g. round(t*fs) for time scales t in
%                 seconds (default = [], use 'num_scales'). Positive integers,
%                 used sorted and without repeats; replaces 'num_scales'. Scale 1
%                 is dropped for 'std' and 'var', and scales whose coarse-grained
%                 series is too short for the embedding (fewer than m*tau+2
%                 samples at the last offset) are dropped, with a warning.
%   'StableMinBins': an entropy is reported only when the offset series pooled
%                 at a scale hold at least this many points in total, an offset
%                 series of n points counting n - m*(tau-1) (its m+1 templates
%                 plus m: n when tau = 1; phi values are summed over the offsets
%                 before the log). Below it the scale is NaN, with a warning.
%                 The default 100 is 10^m for m = 2: raise it to 10^m with a
%                 larger m.
%   'Parallel'  : parallelize offsets within a scale when useful (default = false)
%   'Progress'  : show progress (default = true)
%   'blockSize' : block size for exact blocked fallback (default = 2000)
%   'pdistMaxGB': max GB allowed for pdist temporary vector (default = 2.0);
%                 in parallel, shared by the workers that run at once
%
% Outputs:
%   RCmvMFE     : [1 x num_scales] refined composite multivariate multiscale fuzzy entropy
%   scales      : 1:num_scales (2:num_scales for 'std' and 'var'), or the
%                 'scales' retained
%
% Notes:
%   • Channels are z-score normalized across time; missing samples are interpolated,
%     and channels without usable data are left out (with a warning).
%   • The similarity bound is scaled as r = sr * sum(std(X_k)).
%   • Coarse-graining uses the external coarsegrain() helper.
%   • Pairwise similarities are computed exactly via fuzzy_pairmean_cheby_exact(),
%     which uses pdist when memory allows and an exact blocked fallback otherwise.
%   • This implementation follows the original RCmvMFE structure where, at each scale,
%     offset-specific phi_m and phi_m+1 terms are summed across offsets and the entropy
%     is computed as log(sum(phi_m) / sum(phi_m+1)).
%
% References:
%   Azami, H., & Escudero, J. (2017). Refined composite multivariate generalized
%     multiscale fuzzy entropy: A tool for complexity analysis of multichannel signals.
%     Physica A, 465, 261-276.
%   Ahmed, M. U., & Mandic, D. P. (2011). Multivariate multiscale entropy: A tool for
%     complexity analysis of multichannel data. Phys Rev E, 84, 061918.
%   Azami, H., Smith, K., & Escudero, J. (2016). MEMD-enhanced multivariate fuzzy
%     entropy for the evaluation of complexity in biomedical signals. Proc IEEE EMBC
%     2016, 3761-3764.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

% ---------- Parse inputs ----------
p = inputParser;
p.addRequired('data', @(x) (isstruct(x) && isfield(x,'data')) || isnumeric(x));
p.addParameter('m', 2, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('r', 0.15, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 2);
p.addParameter('tau', 1, @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('n', 2, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('coarsing', 'mean', @(s) any(strcmpi(s, {'mean','median','std','sd','standard deviation','var','variance'})));
p.addParameter('num_scales', 15, @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('scales', [], @(x) isempty(x) || (isnumeric(x) && isreal(x) && isvector(x) && all(isfinite(x)) && all(x >= 1) && all(x == round(x))));
p.addParameter('StableMinBins', 100, @(x) isnumeric(x) && isscalar(x) && x >= 1);
p.addParameter('Parallel', false, @(x) islogical(x) && isscalar(x));
p.addParameter('Progress', true, @(x) islogical(x) && isscalar(x));
p.addParameter('blockSize', 2000, @(x) isnumeric(x) && isscalar(x) && x >= 100);
p.addParameter('pdistMaxGB', 2.0, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.parse(data, varargin{:});

sm           = p.Results.m;
sr           = p.Results.r;
stau         = p.Results.tau;
n_exp        = p.Results.n;
coarseType   = lower(p.Results.coarsing);
num_scales   = max(1, floor(p.Results.num_scales));
scaleList    = p.Results.scales;
minBinsStable = p.Results.StableMinBins;
parallelMode = p.Results.Parallel;
showProg     = p.Results.Progress;
blockSize    = p.Results.blockSize;
pdistMaxGB   = p.Results.pdistMaxGB;

if isempty(scaleList) && num_scales < 5
    error('compute_RCmvMFE:TooFewScales', ...
        'Multiscale entropy cannot be computed with less than 5 scales.');
end

% ---------- Coerce data ----------
if isstruct(data)
    X = double(data.data);
else
    X = double(data);
end
if size(X,1) > size(X,2)
    X = X.';
end
[nChan, nSamp] = size(X);

% ---------- Fill missing samples, normalize per channel ----------
[X, badCh] = prep_channels(X);
if any(badCh)
    warning('compute_RCmvMFE: %d channel(s) without usable data left out.', nnz(badCh));
    X(badCh,:) = [];
    nChan = size(X,1);
end

% ---------- Original r scaling ----------
r = sr * sum(std(X, 0, 2));

% ---------- Embedding vectors ----------
M   = sm   * ones(1, nChan);
Tau = stau * ones(1, nChan);

% ---------- Outputs ----------
% Exclude scale 1 for std/var operators (std of single-sample bin = 0)
ct = lower(strtrim(coarseType));
stdvarOp = any(strcmp(ct, {'std','sd','standard deviation','var','variance'}));
if isempty(scaleList)
    if stdvarOp
        scales   = 2:num_scales;
        scaleVec = 2:num_scales;
    else
        scales   = 1:num_scales;
        scaleVec = 1:num_scales;
    end
else
    % Explicit scale list (replaces num_scales)
    scales = unique(double(scaleList(:))).';
    if stdvarOp && scales(1) == 1
        warning('compute_RCmvMFE:Scale1Dropped', ...
            'Dropping scale 1 for std/var coarse-graining (std of single-sample bin = 0).');
        scales(1) = [];
    end
    if isempty(scales)
        error('compute_RCmvMFE:NoScales', ['No scale left: scale 1 was the only scale ' ...
            'requested, and spread coarse-graining (SD or variance) starts at scale 2.']);
    end
    % The last offset has the shortest coarse-grained series; below m*tau+2
    % samples compute_mvFE_local has fewer than 2 vectors and returns NaN
    tooCoarse = floor((nSamp - scales + 1) ./ scales) < sm*stau + 2;
    if any(tooCoarse)
        warning('compute_RCmvMFE:ReducingScales', ...
            'Dropping scales %s to keep >=%g coarse-grained samples (m*tau+2) at every offset.', ...
            mat2str(scales(tooCoarse)), sm*stau + 2);
        scales = scales(~tooCoarse);
    end
    if isempty(scales)
        error('compute_RCmvMFE:NoScales', ...
            'No scale left to compute (%d samples). Provide longer data or finer scales.', nSamp);
    end
    scaleVec = scales;
end
RCmvMFE = nan(1, numel(scales));

% phi is summed over the offsets before the log, so StableMinBins applies to
% the points of all offset series of a scale together
pooledPts = zeros(1, numel(scaleVec));
for si = 1:numel(scaleVec)
    pooledPts(si) = pooled_points(nSamp, scaleVec(si), sm*(stau-1));
end
shortScale = pooledPts < minBinsStable;
if all(shortScale)
    nNeed = nSamp;   % shortest data giving a value at the finest scale
    while pooled_points(nNeed, scaleVec(1), sm*(stau-1)) < minBinsStable
        nNeed = nNeed + 1;
    end
    warning('compute_RCmvMFE:AllScalesShort', ...
        'No entropy value: %d samples, while scale %d needs at least %d (StableMinBins %d, m %g, tau %g).', ...
        nSamp, scaleVec(1), nNeed, minBinsStable, sm, stau);
elseif any(shortScale)
    warning('compute_RCmvMFE:ShortSeries', ...
        'Entropy set to NaN at scales %s: fewer than %d points, n - m*(tau-1) per offset, pooled over the offset series (StableMinBins).', ...
        mat2str(scaleVec(shortScale)), minBinsStable);
end

% ---------- Header ----------
doPar = parallelMode && has_parallel();
if showProg
    parStr = 'off';
    if doPar
        parStr = 'on';
    end
    fprintf('RCmvMFE: channels=%d | m=%g, tau=%g, r=%g, n=%g | coarse=%s | scales=%s | parallel=%s\n', ...
        nChan, sm, stau, r, n_exp, coarseType, mat2str(scales), parStr);
end

parMinOffsets = 6;

if showProg
    disp('NOTE: the lower scale factors take much longer than the higher ones.')
end

% ---------- Main loop ----------
for si = 1:numel(scaleVec)
    if shortScale(si), continue, end   % below StableMinBins: stays NaN
    iScale = scaleVec(si);
    if showProg
        fprintf('  computing scale %d/%d...\n', iScale, scaleVec(end));
        tScale = tic;
    end

    fi_m1_vec = zeros(1, iScale);
    fi_m2_vec = zeros(1, iScale);

    % Precompute coarse-grained series on client side
    XsCell = cell(iScale, 1);
    for offset = 1:iScale
        xoff = X(:, offset:end);

        % Match original coarse-graining assumptions:
        % truncate to full blocks before calling column-wise coarsegrain helper
        [nvar, L] = size(xoff);
        J = floor(L / iScale);

        if J == 0
            XsCell{offset} = zeros(nvar, 0);
            continue
        end

        xoff = xoff(:, 1:J*iScale);
        xoff = reshape(xoff, nvar, iScale, J);   % nvar x scale x J

        Xs = zeros(nvar, J);
        for ch = 1:nvar
            % reshape, not squeeze: at scale 1 squeeze turns 1 x 1 x J into J x 1
            Xs(ch, :) = coarsegrain(reshape(xoff(ch, :, :), iScale, J), coarseType);
        end
        XsCell{offset} = Xs;
    end

    if doPar && iScale >= parMinOffsets
        % pdistMaxGB bounds the whole run: shared by the workers that run at once
        pool = gcp; nW = 1;   % the pool parfor would start, if none is open
        if ~isempty(pool), nW = pool.NumWorkers; end
        gbWorker = pdistMaxGB / min(nW, iScale);
        parfor offset = 1:iScale
            Xs = XsCell{offset};
            [~, fi_m1, fi_m2] = compute_mvFE_local(Xs, M, r, n_exp, Tau, blockSize, gbWorker);
            fi_m1_vec(offset) = fi_m1;
            fi_m2_vec(offset) = fi_m2;
        end
    else
        for offset = 1:iScale
            Xs = XsCell{offset};
            [~, fi_m1, fi_m2] = compute_mvFE_local(Xs, M, r, n_exp, Tau, blockSize, pdistMaxGB);
            fi_m1_vec(offset) = fi_m1;
            fi_m2_vec(offset) = fi_m2;
        end
    end

    AA = sum(fi_m1_vec);
    BB = sum(fi_m2_vec);

    if BB > 0 && isfinite(AA) && isfinite(BB)
        RCmvMFE(si) = log(AA / BB);
    else
        RCmvMFE(si) = NaN;
    end

    if showProg
        fprintf('     --> finished scale %d/%d (%.1fs)\n', iScale, scaleVec(end), toc(tScale));
    end
end
end

% =========================================================================
function [mvFE_Out, fi_m1, fi_m2] = compute_mvFE_local(X, M, r, n, tau, blockSize, pdistMaxGB)
% Local multivariate fuzzy entropy core used inside RCmvMFE.
% Matches original assumption that N is the same in m and m+1 normalizations:
%   N = nsamp - max(M)*max(tau)

if iscolumn(M),   M   = M.';   end
if iscolumn(tau), tau = tau.'; end

[nChan, nSamp] = size(X);

max_M   = max(M);
max_tau = max(tau);
nn      = max_M * max_tau;

N = nSamp - nn;
if N < 2
    mvFE_Out = NaN;
    fi_m1 = NaN;
    fi_m2 = NaN;
    return
end

% m embedding
A = embdN_fast(M, tau, X, N);
fi_m1 = fuzzy_pairmean_cheby_exact(A, r, n, blockSize, pdistMaxGB);

% m+1 pooled construction across subspaces
M2 = repmat(M, nChan, 1) + eye(nChan);
dim2 = sum(M) + 1;

B = zeros(nChan * N, dim2, 'double');
row0 = 0;
for h = 1:nChan
    Bh = embdN_fast(M2(h,:), tau, X, N);
    B(row0 + (1:N), :) = Bh;
    row0 = row0 + N;
end

fi_m2 = fuzzy_pairmean_cheby_exact(B, r, n, blockSize, pdistMaxGB);

mvFE_Out = log(fi_m1 / fi_m2);
end

% =========================================================================
function pts = pooled_points(nSamp, s, mTau)
% Points pooled at scale s over the s offset series, each of n points
% counting n - m*(tau-1) = n - mTau (its m+1 templates plus m)
nOff = floor((nSamp - (0:s-1)) / s);
pts  = sum(max(0, nOff - mTau));
end

% =========================================================================
function A = embdN_fast(M, tau, ts, N)
% Fixed-length multivariate delay embedding with exactly N rows.

dim = sum(M);
A = zeros(N, dim, 'double');

col0 = 0;
for j = 1:numel(M)
    mj = M(j);
    tj = tau(j);

    cols = col0 + (1:mj);
    col0 = col0 + mj;

    for k = 1:mj
        idx = (1:N) + (k - 1) * tj;
        if idx(end) > size(ts, 2)
            error('embdN_fast:IndexOverflow', ...
                'Not enough samples for requested embedding and N.');
        end
        A(:, cols(k)) = ts(j, idx).';
    end
end
end