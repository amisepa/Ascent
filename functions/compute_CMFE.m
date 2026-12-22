function [CMFE, scales] = compute_CMFE(data, varargin)
% compute_CMFE  Composite Multiscale Fuzzy Entropy (CMFE).
%
%   [CMFE, scales] = compute_CMFE(data, 'm', 2, 'r', 0.15, 'tau', 1, ...
%                                 'n', 2, 'coarsing', 'mean', ...
%                                 'Mode', 'local', 'num_scales', 30, 'zNorm', 0)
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
%   'Mode'            : 'local' | 'global' (default = 'local')
%   'num_scales'      : requested number of scales (default = 30)
%   'zNorm'           : varying-tolerance rescaling, integer 0-4 (default 0 = OFF)
%                       0  fixed tolerance across scales (classic)
%                       1  r*std^n (same as z-scoring each series) / 2  r*var
%                       3  r*mad(mean)^n / 4  r*mad(median)^n
%                       A SINGLE tolerance is computed per scale (from the
%                       unshifted coarse-grained series) and shared across all
%                       offsets, so the composite average stays coherent.
%   'IncludeScale1'   : include scale 1 (= plain FuzzEn) (default = false).
%                       Ignored for 'std'/'var' (single-point spread is undefined).
%   'scales'          : explicit scale factors, e.g. round(t*fs) for time scales
%                       t in seconds (default = [], use 'num_scales'). Positive
%                       integers, used sorted and without repeats; replaces
%                       'num_scales' and 'IncludeScale1'. Scale 1 is dropped for
%                       'std'/'var', and scales with fewer than MinSamplesPerBin
%                       coarse bins are dropped, with a warning.
%   'MinSamplesPerBin': minimum coarse-grained bins for a valid FE estimate (default = 4)
%   'StableMinBins'   : an entropy is reported only when every offset series of
%                       n points has n - m*(tau-1) >= StableMinBins (its m+1
%                       templates plus m: n when tau = 1; CMFE averages the
%                       FuzzEn of the s offset series). Below it the scale is
%                       NaN, with a warning. The default 100 is 10^m for m = 2:
%                       raise it to 10^m with a larger m.
%   'Parallel'        : true/false (default = true)
%   'Progress'        : true/false (default = true)
%   'Breaks'          : first sample of each new segment (epochs, boundaries;
%                       default none). Each segment is coarse-grained on its own
%                       and templates stay within a segment (pooled over segments).
%
% Outputs
%   CMFE   : [n_channels x numel(scales)] composite multiscale fuzzy entropy
%   scales : scales retained
%
% Notes
%   • CMFE averages Fuzzy Entropy values across shifted coarse-grained series.
%   • This differs from RCMFE, which averages phi_m and phi_m+1 first, then
%     computes the log-ratio.
%   • The signal is z-scored once per channel; the coarse-grained series is
%     NOT re-normalized. With zNorm=0 the tolerance r is fixed across scales;
%     with zNorm>0 it is rescaled per scale (shared across offsets).
%   • Scale 1 is skipped by default so the scale range matches the other
%     multiscale measures (MSE, MFE, mMSE). Set IncludeScale1=true to add it
%     for mean/median coarse-graining.
%   • For best agreement with the original FuzEn-style literature, use
%     'Mode','local'. Use 'global' for a SampEn-like variant.
%
% References:
%   Wu, S.-D., Wu, C.-W., Lin, S.-G., Wang, C.-C., & Lee, K.-Y. (2013). Time series
%     analysis using composite multiscale entropy. Entropy, 15, 1069-1084.
%   Azami, H., Fernandez, A., & Escudero, J. (2017). Refined multiscale fuzzy entropy
%     based on standard deviation for biomedical signal analysis. Med Biol Eng Comput,
%     55, 2037-2052.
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
p.addParameter('Mode','local',         @(s) any(strcmpi(s,{'local','global'})));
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
modeType     = lower(p.Results.Mode);
nScales_req  = p.Results.num_scales;
zNorm        = p.Results.zNorm;
incScale1    = p.Results.IncludeScale1;
scaleList    = p.Results.scales;
minBinsHard  = p.Results.MinSamplesPerBin;
minBinsStable = p.Results.StableMinBins;
parallelMode = p.Results.Parallel;
showProg     = p.Results.Progress;
breaks       = p.Results.Breaks;

if isstruct(data), X = double(data.data); else, X = double(data); end
if size(X,1) > size(X,2), X = X.'; end
[nch, nSamp] = size(X);

segLens = segment_lengths(nSamp, breaks);
maxS = max_scale(segLens, minBinsHard);
isSpread = ismember(lower(strtrim(coarseType)), {'sd','std','standard deviation','var','variance'});
if isempty(scaleList)
    S = max(1, floor(nScales_req));
    if S > maxS
        warning('compute_CMFE:ReducingScales', ...
            'Reducing num_scales from %d to %d to keep >=%d coarse bins at every scale.', ...
            S, maxS, minBinsHard);
        S = maxS;
    end
    if S < 1, S = 1; end

    % Scale range: skip scale 1 by default (matches MSE/MFE/mMSE). Include it only
    % when explicitly requested and only for mean/median coarse-graining.
    if incScale1 && ~isSpread
        scales = 1:S;
    else
        if incScale1 && isSpread
            warning('compute_CMFE:Scale1Dropped', 'compute_CMFE: IncludeScale1 ignored for spread coarse-graining (single-point spread is undefined).');
        end
        scales = 2:S;
    end
    if isempty(scales)
        error('compute_CMFE:NoScales', 'compute_CMFE: not enough samples/scales to compute even scale 2. Provide longer data or increase num_scales.');
    end
else
    % Explicit scale list (replaces num_scales and IncludeScale1)
    scales = unique(double(scaleList(:))).';
    if isSpread && scales(1) == 1
        warning('compute_CMFE:Scale1Dropped', ...
            'Dropping scale 1 for spread coarse-graining (single-point spread is undefined).');
        scales(1) = [];
    end
    if isempty(scales)
        error('compute_CMFE:NoScales', ['No scale left: scale 1 was the only scale ' ...
            'requested, and spread coarse-graining (SD or variance) starts at scale 2.']);
    end
    tooCoarse = scales > maxS;
    if any(tooCoarse)
        warning('compute_CMFE:ReducingScales', ...
            'Dropping scales %s to keep >=%d coarse bins at every scale.', ...
            mat2str(scales(tooCoarse)), minBinsHard);
        scales = scales(~tooCoarse);
    end
    if isempty(scales)
        error('compute_CMFE:NoScales', ...
            'No scale left to compute (%d samples, >=%d coarse bins needed). Provide longer data or finer scales.', ...
            nSamp, minBinsHard);
    end
end

% CMFE averages the FuzzEn of the s offset series, so every one of them must
% reach StableMinBins; the last offset has the shortest series. A series of
% n points counts n - m*(tau-1): its m+1 templates (n - m*tau) plus m.
minPts     = minBinsStable + numel(segLens)*m*(tau-1);
shortScale = segment_bins(segLens, scales, scales) < minPts;   % the last offset has the fewest
if all(shortScale)
    warning('compute_CMFE:AllScalesShort', ...
        'No entropy value: %d samples, while scale %d needs at least %d (StableMinBins %d, m %g, tau %g).', ...
        nSamp, scales(1), scales(1) * (ceil(minPts) + 1) - 1, minBinsStable, m, tau);
elseif any(shortScale)
    warning('compute_CMFE:ShortSeries', ...
        'Entropy set to NaN at scales %s: an offset series has fewer than %d points, n - m*(tau-1) (StableMinBins).', ...
        mat2str(scales(shortScale)), minBinsStable);
end

[Xz, badCh] = prep_channels(X);   % fills missing samples, z-scores
CMFE = nan(nch, numel(scales));

if showProg
    state = ternary(parallelMode && has_parallel(), 'on', 'off');
    scaleStr = ternary(all(diff(scales) == 1), sprintf('%d:%d', scales(1), scales(end)), mat2str(scales));
    fprintf('CMFE: %d ch | m=%g, tau=%g, r=%g, n=%g | coarse=%s | mode=%s | zNorm=%d | scales=%s | parallel=%s\n', ...
        nch, m, tau, r, n_exp, coarse_label(coarseType), upper(modeType), zNorm, scaleStr, state);
end

useWB = ~parallelMode && usejava('desktop') && showProg;
hWB = [];
if useWB
    try, hWB = waitbar(0, 'Computing CMFE...', 'Name', 'compute_CMFE'); catch, hWB = []; end
end

useDQ = parallelMode && has_parallel() && showProg;
if useDQ
    dq = parallel.pool.DataQueue;
    nDone = 0;
    afterEach(dq, @notifyProgress);
else
    dq = [];   % placeholder: referenced in parfor but only sent to when useDQ
end

if parallelMode && has_parallel()
    parfor ch = 1:nch
        sig = Xz(ch,:);
        v = nan(1, numel(scales));

        for ii = 1:numel(scales)
            if shortScale(ii), continue, end   % below StableMinBins: stays NaN
            s   = scales(ii);
            r_s = scale_tolerance(sig, s, coarseType, r, zNorm, minBinsHard, m, n_exp, breaks);

            fe_vals = nan(1, s);
            for off = 1:s
                [cg, cgBreaks] = coarse_segments(sig, s, coarseType, off, breaks);
                if numel(cg) < max(minBinsHard, m+1), continue; end

                [fe, ~, ~] = fuzz_engine_raw(cg, m, r_s, n_exp, tau, ...
                    'exponential', false, 2000, 2.0, modeType, cgBreaks);
                fe_vals(off) = double(fe);
            end

            valid = isfinite(fe_vals);
            if any(valid), v(ii) = mean(fe_vals(valid)); end
        end

        CMFE(ch,:) = v;
        if useDQ, send(dq,1); end
    end
else
    for ch = 1:nch
        sig = Xz(ch,:);
        v = nan(1, numel(scales));

        for ii = 1:numel(scales)
            if shortScale(ii), continue, end   % below StableMinBins: stays NaN
            s   = scales(ii);
            r_s = scale_tolerance(sig, s, coarseType, r, zNorm, minBinsHard, m, n_exp, breaks);

            fe_vals = nan(1, s);
            for off = 1:s
                [cg, cgBreaks] = coarse_segments(sig, s, coarseType, off, breaks);
                if numel(cg) < max(minBinsHard, m+1), continue; end

                [fe, ~, ~] = fuzz_engine_raw(cg, m, r_s, n_exp, tau, ...
                    'exponential', false, 2000, 2.0, modeType, cgBreaks);
                fe_vals(off) = double(fe);
            end

            valid = isfinite(fe_vals);
            if any(valid), v(ii) = mean(fe_vals(valid)); end
        end

        CMFE(ch,:) = v;
        if ~isempty(hWB) && isvalid(hWB)
            try, waitbar(ch/nch, hWB, sprintf('Computing CMFE... (%d/%d)', ch, nch)); catch, end
        end
    end
    if ~isempty(hWB) && isvalid(hWB), try, close(hWB); catch, end, end
end
CMFE(badCh,:) = NaN;   % no usable data (all missing or flat)

    function notifyProgress(~)
        nDone = nDone + 1;
        step = max(1, round(0.05*nch));
        if nDone == 1 || nDone == nch || mod(nDone, step) == 0
            fprintf('  progress: ch %d/%d\n', nDone, nch);
        end
    end
end

%% Local helpers

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end