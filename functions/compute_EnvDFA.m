function [expo, cv, info] = compute_EnvDFA(data, fs, varargin)
% compute_EnvDFA  Detrended fluctuation analysis (DFA) of the amplitude envelope
%   of band-limited activity, per channel or component.
%
%   [expo, cv, info] = compute_EnvDFA(data, fs, 'Bands', [4 8; 8 13; 13 30])
%
% The exponent describes how the amplitude of a rhythm fluctuates over seconds
% to tens of seconds: 0.5 means that its fluctuations are uncorrelated at the
% scales fitted, 0.5-1 that they have long-range temporal correlations
% (Linkenkaer-Hansen et al. 2001). It is not a measure of health or of chaos,
% and a value above 0.5 does not prove that the brain is near criticality.
% DFA of the raw signal is another quantity, set mainly by the 1/f slope.
%
% Inputs:
%   data        : [signals x samples]
%   fs          : sampling rate (Hz)
%   'Bands'     : [bands x 2] in Hz (default [4 8; 8 13; 13 30])
%   'FitRange'  : [min max] window length in s, for every band. Default []:
%                 from 16 cycles of the band's lowest frequency (2 s for alpha,
%                 as published) to 30 s (2.5 times the start for bands below
%                 1.3 Hz) or 10% of the data, whichever is less. A band needs about
%                 320/f_low s of continuous data: 80 s for theta, 40 s for alpha.
%                 Window lengths are on a fixed grid (..., 2, 2.5, 3.2, 4, 5, 6.3,
%                 7.9, 10, 12.6, 15.8, 20, 25.1, 31.6, 39.8 s), so the last one
%                 is 25.1 s from 1.3 Hz up
%   'Breaks'    : first sample of each new segment (boundary events, epochs).
%                 Neither the filter nor a window crosses a break, nor a run of
%                 missing samples (NaN); windows are pooled over segments (default [])
%   'Progress'  : print one line per band (default true)
%
% Outputs:
%   expo        : [signals x bands] DFA exponent. NaN when fewer than 4 window
%                 lengths are left to fit (data too short for that band)
%   cv          : [signals x bands] coefficient of variation of the envelope
%                 (SD/mean; 0.523 for stationary Gaussian noise, whatever the band)
%   info        : .bands, .window_s {bands} window lengths, .F {bands} fluctuation
%                 [signals x windows] of the envelope divided by its mean,
%                 .n_windows {bands}, .fit_s [bands x 2] range fitted, .r2
%                 [signals x bands], .band_power [signals x bands] mean power of
%                 the band-passed signal (squared data unit; it includes the
%                 filter's leakage, see Method), for use as a
%                 covariate, .duration_s
%
% Method (Hardstone et al. 2012):
%   1. Band-pass: Hamming-windowed sinc FIR, two cycles of the lowest frequency
%      long (as in NBT). Such a short filter also passes part of the neighbouring
%      frequencies: the 13-30 Hz filter keeps 27% of the amplitude at 10 Hz, the
%      8-13 Hz filter 41% at 6 and 15 Hz. In eyes-closed data, the beta envelope
%      can therefore follow alpha. The filter is complex (its real part is the usual band-pass), so the
%      modulus of its output is the envelope without a Hilbert transform and
%      its edge effects. Samples where the filter overlaps an edge are left out.
%   2. Cumulative sum of the envelope, divided by its mean, minus 1.
%   3. Windows at 10 lengths per decade with 50% overlap, linear detrending in
%      each; F is the MEAN over windows of the RMS residual (as in NBT and
%      crosci; Peng's original, nolds and NeuroKit2 take the root of the mean
%      square over windows, which gives slightly different values).
%   4. Least-squares slope of log10(F) against log10(window length).
%
% The filter itself correlates the envelope over short times: long white noise
% gives .54 (theta), .53 (alpha) and .51 (beta) with the default fit range, not
% .50. Use surrogates ('surrogates' in ascent_compute) rather than 0.5 as the
% reference.
%
% References:
%   Linkenkaer-Hansen, K., Nikouline, V. V., Palva, J. M., & Ilmoniemi, R. J.
%     (2001). Long-range temporal correlations and scaling behavior in human
%     brain oscillations. J Neurosci, 21, 1370-1377.
%   Hardstone, R., Poil, S.-S., Schiavone, G., et al. (2012). Detrended
%     fluctuation analysis: a scale-free view on neuronal oscillations. Front
%     Physiol, 3, 450.
%   Peng, C.-K., Buldyrev, S. V., Havlin, S., et al. (1994). Mosaic organization
%     of DNA nucleotides. Phys Rev E, 49, 1685-1689.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

p = inputParser;
p.addParameter('Bands', [4 8; 8 13; 13 30], @(x) isnumeric(x) && size(x,2) == 2);
p.addParameter('FitRange', [], @(x) isempty(x) || (isnumeric(x) && numel(x) == 2));
p.addParameter('Breaks', [], @isnumeric);
p.addParameter('Progress', true, @(x) isscalar(x));
p.parse(varargin{:});
o = p.Results;
bands = double(o.Bands);
if any(bands(:,1) <= 0) || any(bands(:,2) <= bands(:,1)) || any(bands(:,2) >= fs/2)
    error('compute_EnvDFA: each band must be [low high] in Hz with 0 < low < high < %g (half the sampling rate).', fs/2);
end
if ~isempty(o.FitRange) && ~(o.FitRange(1) > 0 && o.FitRange(2) > o.FitRange(1))
    error('compute_EnvDFA: FitRange must be [min max] in seconds.');
end

if isvector(data), data = data(:).'; end
[X, dead] = prep_channels(double(data));   % gaps filled, z-scored
sd = std(double(data), 0, 2, 'omitnan');
[nSig, N] = size(X);
nB = size(bands, 1);
% Missing samples (NaN) are left out, as breaks: filled in, a gap would be a
% straight line, which looks both correlated and irreversible
ok = all(isfinite(data(~dead,:)), 1);
[first, last] = segment_limits(N, o.Breaks, ok);

expo = nan(nSig, nB); cv = expo; r2 = expo; pw = expo;
info = struct('bands', bands, 'window_s', {cell(1,nB)}, 'F', {cell(1,nB)}, ...
    'n_windows', {cell(1,nB)}, 'fit_s', nan(nB,2), 'r2', r2, 'band_power', pw, ...
    'duration_s', zeros(1,nB), 'average', 'mean of the per-window RMS');

for b = 1:nB
    % --- Envelope, segment by segment
    h = analytic_bandpass(bands(b,:), fs);
    E = cell(1, numel(first));
    for s = 1:numel(first)
        E{s} = abs(conv_valid(X(:, first(s):last(s)), h));   % empty if shorter than the filter
    end
    len = cellfun(@(e) size(e,2), E);
    E = E(len > 0); len = len(len > 0);
    nE = sum(len);
    info.duration_s(b) = nE / fs;
    if nE < 2, continue, end
    A  = [E{:}];                             % [signals x envelope samples]
    mu = mean(A, 2);
    cv(:,b) = std(A, 0, 2) ./ mu;
    pw(:,b) = mean(A.^2, 2) / 2 .* sd.^2;    % power of the real signal, in data units
    mu(dead) = 1;
    Y = cumsum(A ./ mu - 1, 2);              % profile; a window's line fit removes any offset
    ends = cumsum(len); starts = ends - len + 1;

    % --- Window lengths: 10 per decade, on a grid in seconds common to all data
    if isempty(o.FitRange), fit = [16 / bands(b,1), min(max(30, 40 / bands(b,1)), .1 * nE / fs)];
    else,                   fit = o.FitRange;
    end
    tw = 10 .^ ((-5:20) / 10);               % 0.32 to 100 s
    w  = round(tw * fs);
    keep = w >= 8 & tw <= max(fit(2), .1 * nE / fs) * 1.001 & w <= max(len);
    tw = tw(keep); w = w(keep);
    F = nan(nSig, numel(w)); nW = zeros(1, numel(w));
    for k = 1:numel(w)
        step = max(1, round(w(k) / 2));
        on = arrayfun(@(i) starts(i):step:ends(i)-w(k)+1, 1:numel(len), 'UniformOutput', false);
        on = [on{:}];                        % window onsets, none crossing a break
        nW(k) = numel(on);
        if isempty(on), continue, end
        t  = ((1:w(k)).' - (w(k)+1)/2); t = t / norm(t);
        ix = on + (0:w(k)-1).';              % [w x windows]
        for c = 1:nSig
            R = reshape(Y(c, ix), w(k), []);
            R = R - mean(R, 1);
            R = R - t * (t.' * R);
            F(c,k) = mean(sqrt(mean(R.^2, 1)));
        end
    end

    % --- Fit (1% tolerance on the limits: the grid has 1.995 s for 2 s). With
    % segments, long windows fit in few of them: at least 10 windows per length
    use = tw >= fit(1)*.99 & tw <= fit(2)*1.01 & nW >= 10;
    info.window_s{b} = w / fs; info.F{b} = F; info.n_windows{b} = nW;
    F(dead,:) = NaN; info.F{b}(dead,:) = NaN;
    if nnz(use) >= 4
        x  = log10(w(use) / fs).'; x = x - mean(x);
        L  = log10(F(:,use)).';              % [windows x signals]
        L0 = L - mean(L, 1);
        sl = (x.' * L0) / (x.' * x);
        expo(:,b) = sl;
        r2(:,b)   = 1 - sum((L0 - x * sl).^2, 1) ./ sum(L0.^2, 1);
        wu = w(use) / fs;
        info.fit_s(b,:) = wu([1 end]);
    end
    if o.Progress
        if isnan(info.fit_s(b,1))
            fprintf('EnvDFA %g-%g Hz: no fit (%.3g s of data; windows from %.3g s to 10%% of the data give fewer than 4 lengths)\n', ...
                bands(b,:), nE/fs, fit(1));
        else
            fprintf('EnvDFA %g-%g Hz: mean exponent %.3f, fit %.3g-%.3g s (%d window lengths)\n', ...
                bands(b,:), mean(expo(:,b), 'omitnan'), info.fit_s(b,:), nnz(use));
        end
    end
end
noFit = isnan(info.fit_s(:,1));
if any(noFit)
    warning('ascent:shortData', ['compute_EnvDFA: no exponent for %s Hz. The fit needs at least ' ...
        '4 window lengths from 16 cycles of the lowest frequency, up to 10%% of the data, each ' ...
        'fitting at least 10 times in the continuous segments: about %s s of data (here %.3g s in ' ...
        'all; longest continuous segment %.3g s, as epochs, boundary events and missing samples ' ...
        'cut the data).'], strjoin(compose('%g-%g', bands(noFit,:)), ', '), ...
        strjoin(compose('%.0f', 320 ./ bands(noFit,1)), '/'), sum(last - first + 1) / fs, ...
        max(last - first + 1) / fs);
end
expo(dead,:) = NaN; cv(dead,:) = NaN; r2(dead,:) = NaN; pw(dead,:) = NaN;
info.r2 = r2; info.band_power = pw;
end


function h = analytic_bandpass(band, fs)
% Complex FIR: a Hamming-windowed sinc low-pass shifted to the band's centre.
% Unit gain at the centre for the real band-pass (modulus = envelope).
ord = 2 * ceil(fs / band(1));                % two cycles of the lowest frequency, even
n   = -ord/2:ord/2;
fc  = diff(band) / 2 / fs;                   % half-width, cycles per sample
f0  = mean(band) / fs;
g   = 2 * fc * ones(size(n));
nz  = n ~= 0;
g(nz) = sin(2*pi*fc*n(nz)) ./ (pi*n(nz));
g   = g .* (.54 + .46 * cos(2*pi*n/ord));
h   = 2 * g / sum(g) .* exp(2i*pi*f0*n);
end


function Y = conv_valid(X, h)
% Convolution of each row with h, only where h fits entirely in the data
N = size(X,2); L = numel(h);
if N < L, Y = zeros(size(X,1), 0); return, end
nf = N;                                      % circular wrap affects the first L-1 samples only
while max(factor(nf)) > 7, nf = nf + 1; end
Y = ifft(fft(X, nf, 2) .* fft(h, nf), [], 2);
Y = Y(:, L:N);
end
