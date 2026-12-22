function [MSE, scales, CI] = compute_MSE(data, varargin)
% compute_MSE  Multiscale Entropy (Costa-style) across multichannel data.
%
%   [MSE, scales, CI] = compute_MSE(data, 'm', 2, 'r', 0.15, 'tau', 1, ...
%                               'coarsing','mean', 'num_scales', 30, ...
%                               'zNorm', 0, 'IncludeScale1', false, ...
%                               'MinSamplesPerBin', 4, 'StableMinBins', 100, ...
%                               'Parallel', true, 'Progress', true)
%
%   Classic Costa-style multiscale entropy (Costa et al., 2002, 2005) using the
%   fast, memory-safe SampEn engine from compute_SampEn.
%
%   ALGORITHM (classic, default):
%     1. Each channel is z-scored ONCE over the whole recording.
%     2. At each temporal scale s, the series is coarse-grained into
%        non-overlapping windows of length s (mean by default).
%     3. SampEn of the coarse-grained series is computed with a tolerance r
%        that is FIXED across scales (r is a fraction of the original SD).
%        The coarse-grained series is NOT re-normalised, so the natural
%        decrease of variance across scales is preserved (this is what MSE
%        is meant to measure).
%
%   Outputs:
%     MSE    : [n_channels x n_scales] entropy per channel and scale
%     scales : vector of scale factors actually used
%     CI     : [n_channels x 1] complexity index = sum of MSE across scales
%
%   GUI-tunable parameters (same names/behaviour as before):
%     'm'          embedding dimension               (default 2)
%     'r'          tolerance, fraction of SD          (default 0.15)
%     'tau'        time delay for SampEn embedding    (default 1)
%     'coarsing'   coarse-graining statistic          (default 'mean')
%                  {'mean','median','std','var'}
%     'num_scales' requested number of scales         (default 30)
%
%   Command-line / advanced parameters:
%     'zNorm'        varying-tolerance rescaling, integer 0-4 (default 0 = OFF)
%                     0  fixed tolerance across scales (classic Costa)
%                     1  r*std  of each coarse-grained series
%                     2  r*var  of each coarse-grained series
%                     3  r*mad  (mean absolute deviation)
%                     4  r*mad  (median absolute deviation)
%                     See Castiglioni et al. (2017) for the fixed vs varying
%                     tolerance discussion.
%     'IncludeScale1' include scale 1 (= plain SampEn)  (default false).
%                     Ignored, with a warning, for 'std'/'var' (the spread
%                     of a single sample is undefined).
%     'scales'        explicit scale factors, e.g. round(t*fs) for time
%                     scales t in seconds (default [] = use 'num_scales').
%                     Positive integers, used sorted and without repeats;
%                     replaces 'num_scales' and 'IncludeScale1' (scale 1 is
%                     dropped for 'std'/'var'). Scales with fewer than
%                     MinSamplesPerBin coarse bins are dropped with a warning.
%     'MinSamplesPerBin' coarser scales than nSamples/MinSamplesPerBin are
%                     dropped (default 4)
%     'StableMinBins' an entropy is reported only when its coarse-grained
%                     series of n points has n - m*(tau-1) >= StableMinBins
%                     (its m+1 templates plus m: n when tau = 1); below it the
%                     scale is NaN, with a warning. The default 100 is 10^m
%                     for m = 2: raise it to 10^m with a larger m.
%     'Breaks'          first sample of each new segment (epochs, boundaries;
%                       default none). Each segment is coarse-grained on its own
%                       and templates stay within a segment; the counts are
%                       pooled over segments (Grandy et al. 2016).
%     'Parallel','Progress' as before.
%
%   NOTE ON DEFAULTS: the default coarse-graining is now 'mean' (classic
%   Costa MSE). 'std'/'var' coarse-graining yield generalized MSE
%   (Costa & Goldberger, 2015) and remain available as options.
%
% References:
%   Costa, M., Goldberger, A. L., & Peng, C.-K. (2002). Multiscale entropy analysis of
%     complex physiologic time series. Phys Rev Lett, 89, 068102.
%   Costa, M. D., & Goldberger, A. L. (2015). Generalized multiscale entropy analysis:
%     Application to quantifying the complex volatility of human heartbeat time series.
%     Entropy, 17, 1197-1203.
%   Azami, H., & Escudero, J. (2018). Coarse-graining approaches in univariate
%     multiscale sample and dispersion entropy. Entropy, 20, 138.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

% ---------------- Parse inputs ----------------
p = inputParser;
p.addRequired('data', @(x) (isstruct(x) && isfield(x,'data')) || (isnumeric(x) && ndims(x)==2));
p.addParameter('m', 2,                 @(x) isnumeric(x) && isscalar(x) && x>0);
p.addParameter('r', 0.15,              @(x) isnumeric(x) && isscalar(x) && x>0 && x<2);
p.addParameter('tau', 1,               @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('coarsing','mean',      @(s) any(strcmpi(s,{'median','mean','std','sd','standard deviation','var','variance'})));
p.addParameter('num_scales', 30,       @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('zNorm', 0,            @(x) isnumeric(x) && isscalar(x) && ismember(x,0:4));
p.addParameter('IncludeScale1', false, @(x) islogical(x) && isscalar(x));
p.addParameter('scales', [],           @(x) isempty(x) || (isnumeric(x) && isreal(x) && isvector(x) && all(isfinite(x)) && all(x>=1) && all(x==round(x))));
p.addParameter('MinSamplesPerBin', 4,  @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('StableMinBins', 100,   @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('Parallel', true,       @(x) islogical(x) && isscalar(x));
p.addParameter('Progress', true,       @(x) islogical(x) && isscalar(x));
p.addParameter('Breaks', [],          @(x) isnumeric(x) && (isempty(x) || isvector(x)));
p.parse(data, varargin{:});

m             = p.Results.m;
r             = p.Results.r;
tau           = p.Results.tau;
coarseType    = p.Results.coarsing;
nScales_req   = p.Results.num_scales;
zNorm        = p.Results.zNorm;
incScale1     = p.Results.IncludeScale1;
scaleList     = p.Results.scales;
minBinsAll    = p.Results.MinSamplesPerBin;
minBinsStable = p.Results.StableMinBins;
parallelMode  = p.Results.Parallel;
showProgress  = p.Results.Progress;
breaks        = p.Results.Breaks;

% ---------------- Get numeric data ----------------
if isstruct(data)
    X = double(data.data);
else
    X = double(data);
end
if size(X,1) > size(X,2)
    X = X.';
end
[nch, nSamp] = size(X);

% ---------------- Cap S so every scale has >= minBinsAll coarse bins -----
segLens = segment_lengths(nSamp, breaks);
maxS = max_scale(segLens, minBinsAll);
% Scale 1 of a spread statistic would be the SD of a single sample
isSpread = ismember(lower(strtrim(coarseType)), {'sd','std','standard deviation','var','variance'});
if isempty(scaleList)
    S = max(1, floor(nScales_req));
    if S > maxS
        warning('compute_MSE:ReducingScales', ...
            'Reducing num_scales from %d to %d to keep >=%d coarse bins at every scale.', ...
            S, maxS, minBinsAll);
        S = maxS;
    end
    if S < 1
        S = 1;
    end

    if incScale1 && ~isSpread
        scales = 1:S;
    else
        if incScale1 && isSpread
            warning('compute_MSE:Scale1Dropped', ...
                'IncludeScale1 ignored for spread coarse-graining (single-point spread is undefined).');
        end
        scales = 2:S;      % skip scale 1 (plain SampEn), preserved default
    end
    if isempty(scales)
        error('compute_MSE:NoScales', ...
            'Not enough samples/scales to compute even scale 2 (%d samples, >=%d coarse bins per scale). Provide longer data or increase num_scales.', ...
            nSamp, minBinsAll);
    end
else
    % Explicit scale list (replaces num_scales and IncludeScale1)
    scales = unique(double(scaleList(:))).';
    if isSpread && scales(1) == 1
        warning('compute_MSE:Scale1Dropped', ...
            'Dropping scale 1 for spread coarse-graining (single-point spread is undefined).');
        scales(1) = [];
    end
    if isempty(scales)
        error('compute_MSE:NoScales', ['No scale left: scale 1 was the only scale ' ...
            'requested, and spread coarse-graining (SD or variance) starts at scale 2.']);
    end
    tooCoarse = scales > maxS;
    if any(tooCoarse)
        warning('compute_MSE:ReducingScales', ...
            'Dropping scales %s to keep >=%d coarse bins at every scale.', ...
            mat2str(scales(tooCoarse)), minBinsAll);
        scales = scales(~tooCoarse);
    end
    if isempty(scales)
        error('compute_MSE:NoScales', ...
            'No scale left: %d samples give fewer than %d coarse bins at every requested scale.', ...
            nSamp, minBinsAll);
    end
end
nScales = numel(scales);

% Scales whose coarse-grained series is too short for a stable estimate
% stay NaN (mse_one_channel applies the same rule). StableMinBins counts
% n - m*(tau-1) points: the m+1 templates (n - m*tau) plus m.
minHard    = max(minBinsAll, m+1);
minPts     = minBinsStable + numel(segLens)*m*(tau-1);
nBinsAll   = segment_bins(segLens, scales);
shortScale = nBinsAll < minHard | nBinsAll < minPts;
if all(shortScale)
    warning('compute_MSE:AllScalesShort', ...
        'No entropy value: %d samples, while scale %d needs at least %d (StableMinBins %d, m %g, tau %g).', ...
        nSamp, scales(1), scales(1) * ceil(max(minHard, minPts)), minBinsStable, m, tau);
elseif any(shortScale)
    warning('compute_MSE:ShortSeries', ...
        'Entropy set to NaN at scales %s: fewer than %d points, n - m*(tau-1), in the coarse-grained series (StableMinBins).', ...
        mat2str(scales(shortScale)), minBinsStable);
end

% ---------------- Fill missing & z-score per channel (ONCE) --------------
[Xz, badCh] = prep_channels(X);
% After z-scoring SD = 1, so the fixed absolute tolerance is simply r.

% ---------------- Outputs & progress header ------------------------------
MSE = nan(nch, nScales);

coarseLabel = coarse_label(coarseType);

if showProgress
    parOn = parallelMode && has_parallel();
    if all(diff(scales) == 1)
        scaleStr = sprintf('%d..%d', scales(1), scales(end));
    else
        scaleStr = mat2str(scales);
    end
    fprintf('MSE: %d ch | m=%g, tau=%g, r=%g | coarse=%s | zNorm=%d | scales=%s | parallel=%s\n', ...
        nch, m, tau, r, coarseLabel, zNorm, scaleStr, string(parOn));
end

% ---------------- Progress helpers ----------------
useWB = showProgress && ~parallelMode && usejava('desktop');
hWB = [];
if useWB
    try
        hWB = waitbar(0, 'Computing Multiscale Entropy...', 'Name', 'compute_MSE');
    catch
        hWB = [];
    end
end

useDQ = parallelMode && has_parallel() && showProgress;
if useDQ
    dq = parallel.pool.DataQueue;
    nDone = 0;
    afterEach(dq, @notifyProgress);
else
    dq = [];   % placeholder: referenced in parfor but only sent to when useDQ
end

% ---------------- Compute per channel ------------------------------------
if parallelMode && has_parallel()
    parfor ch = 1:nch
        MSE(ch,:) = mse_one_channel(Xz(ch,:), m, r, tau, coarseType, zNorm, ...
            scales, minBinsAll, minBinsStable, false, ch, nch, breaks);
        if useDQ
            send(dq, 1);
        end
    end
else
    for ch = 1:nch
        MSE(ch,:) = mse_one_channel(Xz(ch,:), m, r, tau, coarseType, zNorm, ...
            scales, minBinsAll, minBinsStable, showProgress, ch, nch, breaks);

        if ~isempty(hWB) && isvalid(hWB)
            try
                waitbar(ch/nch, hWB, sprintf('Computing MSE... (%d/%d)', ch, nch));
            catch
            end
        end
    end

    if ~isempty(hWB) && isvalid(hWB)
        try
            close(hWB);
        catch
        end
    end
end

MSE(badCh,:) = NaN;   % no usable data (all missing or flat)

% ---------------- Complexity index (area under the MSE curve) ------------
CI = sum(MSE, 2, 'omitnan');

    function notifyProgress(~)
        nDone = nDone + 1;
        step = max(1, round(0.05 * nch));
        if nDone == 1 || nDone == nch || mod(nDone, step) == 0
            fprintf('  progress: ch %d/%d\n', nDone, nch);
        end
    end
end

% ========================================================================
function v = mse_one_channel(sig, m, r, tau, coarseType, zNorm, scales, ...
    minBinsAll, minBinsStable, showProgress, ch, nch, breaks)

v = nan(1, numel(scales));

for si = 1:numel(scales)
    s = scales(si);

    if s == 1
        cg = sig;
        cgBreaks = breaks;
    else   % windows of s samples, within each segment
        [cg, cgBreaks] = coarse_segments(sig, s, coarseType, 1, breaks);
    end

    nBins     = numel(cg);
    nSeg      = numel(cgBreaks) + 1;
    minNeeded = max([minBinsAll, m+1, minBinsStable + nSeg*m*(tau-1)]);   % points; see StableMinBins
    if nBins < minNeeded
        if showProgress
            fprintf('  [drop] ch %d: scale %d nBins=%d (<%d)\n', ch, s, nBins, minNeeded);
        end
        continue
    end

    % Tolerance: FIXED across scales (zNorm=0), else rescaled per scale.
    if zNorm == 0
        r_s = r;                          % r is a fraction of the (unit) original SD
    else
        f = zNorm_scale(cg, zNorm);
        if ~(isfinite(f) && f > 0), continue, end   % flat series: entropy stays NaN
        r_s = r * f;
    end

    % Exact SampEn of the coarse-grained series as-is, r_s an absolute
    % Chebyshev threshold (what compute_SampEn does with 'ZScore', false)
    v(si) = sampen_exact(cg, m, r_s, tau, [], cgBreaks);
end

if showProgress
    fprintf('  ch %3d/%3d: done\n', ch, nch);
end
end

