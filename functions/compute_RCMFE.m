function [RCMFE, scales] = compute_RCMFE(data, varargin)
% compute_RCMFE  Refined Composite Multiscale Fuzzy Entropy (RCMFE).
%
%   [RCMFE, scales] = compute_RCMFE(data, 'm', 2, 'r', 0.15, 'tau', 1, ...
%                                   'n', 2, 'coarsing', 'mean', ...
%                                   'num_scales', 30, 'zNorm', 0)
%
% Inputs
%   data : EEGLAB EEG struct with .data OR numeric [n_ch x n_samp]
%
% Name-value parameters
%   'm'               : embedding dimension (default = 2)
%   'r'               : similarity bound, fraction of SD (default = 0.15)
%   'tau'             : embedding delay for FuzEn (default = 1)
%   'n'               : fuzzy exponent (default = 2)
%   'coarsing'        : 'mean' | 'median' | 'std' | 'var' (default = 'mean')
%   'num_scales'      : requested number of scales (default = 30)
%   'zNorm'           : varying-tolerance rescaling, integer 0-4 (default 0 = OFF)
%                       0  fixed tolerance across scales (classic)
%                       1  r*std^n (same as z-scoring each series) / 2  r*var
%                       3  r*mad(mean)^n / 4  r*mad(median)^n
%                       A SINGLE tolerance is computed per scale and shared
%                       across ALL offsets. This is required for RCMFE: phi_m
%                       and phi_m+1 are pooled across offsets before the
%                       log-ratio, so every pooled term must use the same r.
%                       Per-offset varying tolerance is NOT valid here and is
%                       therefore not offered.
%   'IncludeScale1'   : include scale 1 (= plain FuzzEn) (default = false).
%                       Ignored for 'std'/'var' (single-point spread is undefined).
%   'scales'          : explicit scale factors, e.g. round(t*fs) for time scales
%                       t in seconds (default = [], use 'num_scales'). Positive
%                       integers, used sorted and without repeats; replaces
%                       'num_scales' and 'IncludeScale1'. Scale 1 is dropped for
%                       'std'/'var', and scales with fewer than MinSamplesPerBin
%                       coarse bins are dropped, with a warning.
%   'MinSamplesPerBin': minimum coarse-grained bins for a valid FE estimate (default = 4)
%   'StableMinBins'   : an entropy is reported only when the offset series pooled
%                       at a scale hold at least this many points in total, an
%                       offset series of n points counting n - m*(tau-1) (its m+1
%                       templates plus m: n when tau = 1; phi values are pooled
%                       over the offsets before the log). Below it the scale is
%                       NaN, with a warning. The default 100 is 10^m for m = 2:
%                       raise it to 10^m with a larger m.
%   'Parallel'        : true/false (default = true)
%   'Progress'        : true/false (default = true)
%   'Breaks'          : first sample of each new segment (epochs, boundaries;
%                       default none). Each segment is coarse-grained on its own
%                       and templates stay within a segment (pooled over segments).
%
% Outputs
%   RCMFE  : [n_channels x numel(scales)] refined composite multiscale fuzzy entropy
%   scales : scales retained (2:S by default, else those of 'scales')
%
% Notes
%   • RCMFE pools phi_m and phi_m+1 across all offset-shifted coarse-grained
%     series first, then computes the log-ratio: log(mean(phi_m) / mean(phi_m+1)).
%   • This differs from CMFE, which computes FuzzyEntropy independently for
%     each offset and then averages those values.
%   • Pooling phi values before the log-ratio reduces variance at coarser
%     scales where fewer offset samples are available.
%   • RCMFE does not expose a 'Mode' parameter and always uses 'local'
%     detrending of embedded vectors (classical FuzEn style).
%   • The signal is z-scored once per channel; the coarse-grained series is
%     NOT re-normalized. With zNorm=0 the tolerance r is fixed across scales.
%   • Scale 1 is skipped by default so the scale range matches the other
%     multiscale measures. Set IncludeScale1=true to add it for mean/median.
%
% References:
%   Azami, H., Fernandez, A., & Escudero, J. (2017). Refined multiscale fuzzy entropy
%     based on standard deviation for biomedical signal analysis. Med Biol Eng Comput,
%     55, 2037-2052.
%   Azami, H., & Escudero, J. (2018). Coarse-graining approaches in univariate
%     multiscale sample and dispersion entropy. Entropy, 20, 138.
%   Chen, W., Zhuang, J., Yu, W., & Wang, Z. (2009). Measuring complexity using
%     FuzzyEn, ApEn, and SampEn. Med Eng Phys, 31, 61-68.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

p = inputParser;
p.addRequired('data', @(x) (isstruct(x) && isfield(x,'data')) || (isnumeric(x) && ndims(x)==2));
p.addParameter('m', 2,                 @(x) isnumeric(x) && isscalar(x) && x>0);
p.addParameter('r', 0.15,              @(x) isnumeric(x) && isscalar(x) && x>0 && x<2);
p.addParameter('tau', 1,               @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('n', 2,                 @(x) isnumeric(x) && isscalar(x) && x>0);
p.addParameter('coarsing','mean',      @(s) any(strcmpi(s,{'median','mean','std','sd','standard deviation','var','variance'})));
p.addParameter('num_scales', 30,       @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('zNorm', 0,             @(x) isnumeric(x) && isscalar(x) && ismember(x,0:4));
p.addParameter('IncludeScale1', false, @(x) islogical(x) && isscalar(x));
p.addParameter('scales', [],           @(x) isempty(x) || (isnumeric(x) && isreal(x) && isvector(x) && all(isfinite(x)) && all(x>=1) && all(x==round(x))));
p.addParameter('MinSamplesPerBin', 4,  @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('StableMinBins', 100,   @(x) isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('Parallel', true,       @(x) islogical(x) && isscalar(x));
p.addParameter('Progress', true,       @(x) islogical(x) && isscalar(x));
p.addParameter('Breaks', [],          @(x) isnumeric(x) && (isempty(x) || isvector(x)));
p.parse(data, varargin{:});

m            = p.Results.m;
r            = p.Results.r;
tau          = p.Results.tau;
n_exp        = p.Results.n;
coarseType   = p.Results.coarsing;
nScales_req  = p.Results.num_scales;
zNorm        = p.Results.zNorm;
incScale1    = p.Results.IncludeScale1;
scaleList    = p.Results.scales;
minBinsHard  = p.Results.MinSamplesPerBin;
minBinsStable = p.Results.StableMinBins;
parallelMode = p.Results.Parallel;
showProg     = p.Results.Progress;
breaks       = p.Results.Breaks;

if isstruct(data)
    X = double(data.data);
else
    X = double(data);
end
if size(X,1) > size(X,2)
    X = X.';
end
[nch, nSamp] = size(X);

segLens = segment_lengths(nSamp, breaks);
maxS = max_scale(segLens, minBinsHard);
isSpread = ismember(lower(strtrim(coarseType)), {'sd','std','standard deviation','var','variance'});
if isempty(scaleList)
    S = max(1, floor(nScales_req));
    if S > maxS
        warning('compute_RCMFE:ReducingScales', ...
            'Reducing num_scales from %d to %d to keep >=%d coarse bins at every scale.', ...
            S, maxS, minBinsHard);
        S = maxS;
    end
    if S < 1, S = 1; end

    % Scale range: skip scale 1 by default (matches MSE/MFE/mMSE/CMFE). Include it
    % only when requested and only for mean/median coarse-graining.
    if incScale1 && ~isSpread
        scales = 1:S;
    else
        if incScale1 && isSpread
            warning('compute_RCMFE:Scale1Dropped', 'compute_RCMFE: IncludeScale1 ignored for spread coarse-graining (single-point spread is undefined).');
        end
        scales = 2:S;
    end
    if isempty(scales)
        error('compute_RCMFE:NoScales', 'compute_RCMFE: not enough samples/scales to compute even scale 2. Provide longer data or increase num_scales.');
    end
else
    % Explicit scale list (replaces num_scales and IncludeScale1)
    scales = unique(double(scaleList(:))).';
    if isSpread && scales(1) == 1
        warning('compute_RCMFE:Scale1Dropped', ...
            'Dropping scale 1 for spread coarse-graining (single-point spread is undefined).');
        scales(1) = [];
    end
    if isempty(scales)
        error('compute_RCMFE:NoScales', ['No scale left: scale 1 was the only scale ' ...
            'requested, and spread coarse-graining (SD or variance) starts at scale 2.']);
    end
    tooCoarse = scales > maxS;
    if any(tooCoarse)
        warning('compute_RCMFE:ReducingScales', ...
            'Dropping scales %s to keep >=%d coarse bins at every scale.', ...
            mat2str(scales(tooCoarse)), minBinsHard);
        scales = scales(~tooCoarse);
    end
    if isempty(scales)
        error('compute_RCMFE:NoScales', ...
            'No scale left to compute (%d samples, >=%d coarse bins needed). Provide longer data or finer scales.', ...
            nSamp, minBinsHard);
    end
end

% RCMFE pools phi over the offsets before the log, so StableMinBins applies
% to the points of all offset series that enter the pool together
pooledPts = zeros(1, numel(scales));
for ii = 1:numel(scales)
    pooledPts(ii) = pooled_points(segLens, scales(ii), max(minBinsHard, m+1), m*(tau-1));
end
shortScale = pooledPts < minBinsStable;
if all(shortScale)
    nNeed = nSamp;   % shortest data giving a value at the finest scale
    while pooled_points(nNeed, scales(1), max(minBinsHard, m+1), m*(tau-1)) < minBinsStable
        nNeed = nNeed + 1;
    end
    warning('compute_RCMFE:AllScalesShort', ...
        'No entropy value: %d samples, while scale %d needs at least %d (StableMinBins %d, m %g, tau %g).', ...
        nSamp, scales(1), nNeed, minBinsStable, m, tau);
elseif any(shortScale)
    warning('compute_RCMFE:ShortSeries', ...
        'Entropy set to NaN at scales %s: fewer than %d points, n - m*(tau-1) per offset, pooled over the offset series (StableMinBins).', ...
        mat2str(scales(shortScale)), minBinsStable);
end

[Xz, badCh] = prep_channels(X);   % fills missing samples, z-scores

coarseLabel = coarse_label(coarseType);

RCMFE = nan(nch, numel(scales));
if showProg
    state = ternary(parallelMode && has_parallel(), 'on', 'off');
    scaleStr = ternary(all(diff(scales) == 1), sprintf('%d:%d', scales(1), scales(end)), mat2str(scales));
    fprintf('RCMFE: %d ch | m=%g, tau=%g, r=%g, n=%g | coarse=%s | zNorm=%d | scales=%s | parallel=%s\n', ...
        nch, m, tau, r, n_exp, coarseLabel, zNorm, scaleStr, state);
end

useWB = ~parallelMode && usejava('desktop') && showProg;
hWB = [];
if useWB
    try
        hWB = waitbar(0, 'Computing RCMFE...', 'Name', 'compute_RCMFE');
    catch
        hWB = [];
    end
end

useDQ = parallelMode && has_parallel() && showProg;
if useDQ
    dq = parallel.pool.DataQueue;
    nDone = 0;
    afterEach(dq, @notifyProgress);
else
    % parfor body references dq only when showProg is true; define a
    % placeholder so the broadcast variable always exists.
    dq = [];
end

if parallelMode && has_parallel()
    parfor ch = 1:nch
        sig = Xz(ch,:);
        v = nan(1, numel(scales));

        for ii = 1:numel(scales)
            if shortScale(ii), continue, end   % below StableMinBins: stays NaN
            s   = scales(ii);
            r_s = scale_tolerance(sig, s, coarseType, r, zNorm, minBinsHard, m, n_exp, breaks);

            phi_m_all  = nan(1, s);
            phi_m1_all = nan(1, s);

            for off = 1:s
                [cg, cgBreaks] = coarse_segments(sig, s, coarseType, off, breaks);
                if numel(cg) < max(minBinsHard, m+1)
                    continue
                end

                [~, pm, pm1] = fuzz_engine_raw(cg, m, r_s, n_exp, tau, 'exponential', false, ...
                    [], [], 'local', cgBreaks);
                phi_m_all(off)  = double(pm);
                phi_m1_all(off) = double(pm1);
            end

            good = isfinite(phi_m_all) & isfinite(phi_m1_all) & phi_m_all > 0 & phi_m1_all > 0;
            if any(good)
                phi_m_bar  = mean(phi_m_all(good));
                phi_m1_bar = mean(phi_m1_all(good));
                v(ii) = log(phi_m_bar / phi_m1_bar);
            end
        end

        RCMFE(ch,:) = v;
        if useDQ
            send(dq, 1);
        end
    end
else
    for ch = 1:nch
        sig = Xz(ch,:);
        v = nan(1, numel(scales));

        for ii = 1:numel(scales)
            if shortScale(ii), continue, end   % below StableMinBins: stays NaN
            s   = scales(ii);
            r_s = scale_tolerance(sig, s, coarseType, r, zNorm, minBinsHard, m, n_exp, breaks);

            phi_m_all  = nan(1, s);
            phi_m1_all = nan(1, s);

            for off = 1:s
                [cg, cgBreaks] = coarse_segments(sig, s, coarseType, off, breaks);
                if numel(cg) < max(minBinsHard, m+1)
                    continue
                end

                [~, pm, pm1] = fuzz_engine_raw(cg, m, r_s, n_exp, tau, 'exponential', false, ...
                    [], [], 'local', cgBreaks);
                phi_m_all(off)  = double(pm);
                phi_m1_all(off) = double(pm1);
            end

            good = isfinite(phi_m_all) & isfinite(phi_m1_all) & phi_m_all > 0 & phi_m1_all > 0;
            if any(good)
                phi_m_bar  = mean(phi_m_all(good));
                phi_m1_bar = mean(phi_m1_all(good));
                v(ii) = log(phi_m_bar / phi_m1_bar);
            end
        end

        RCMFE(ch,:) = v;

        if ~isempty(hWB) && isvalid(hWB)
            try
                waitbar(ch/nch, hWB, sprintf('Computing RCMFE... (%d/%d)', ch, nch));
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
RCMFE(badCh,:) = NaN;   % no usable data (all missing or flat)

    function notifyProgress(~)
        nDone = nDone + 1;
        step = max(1, round(0.05*nch));
        if nDone == 1 || nDone == nch || mod(nDone, step) == 0
            fprintf('  progress: ch %d/%d\n', nDone, nch);
        end
    end
end



%% local helpers

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end

function pts = pooled_points(segLens, s, minHard, mTau)
% Points pooled at scale s over the offset series that enter the average
% (at least minHard points each), each counting n - m*(tau-1) = n - mTau per
% segment. segLens: segment lengths (one: the number of samples)
nOff = segment_bins(segLens, s + zeros(1, s), 1:s);   % points per offset
nOff = nOff(nOff >= minHard);
pts  = sum(max(0, nOff - numel(segLens)*mTau));
end