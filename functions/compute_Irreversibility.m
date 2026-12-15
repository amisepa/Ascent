function [ordinal, moment, info] = compute_Irreversibility(data, fs, varargin)
% compute_Irreversibility  Time irreversibility of each signal: how different it
%   looks when played backwards.
%
%   [ordinal, moment, info] = compute_Irreversibility(data, fs, 'Lags', [4 20 40])
%
% A stationary linear Gaussian signal is statistically the same forwards and
% backwards, whatever its spectrum, so irreversibility points to nonlinear or
% non-Gaussian dynamics (or to an artifact: blinks, heartbeats and muscle bursts
% are asymmetric in time). It says nothing on chaos.
%
% Inputs:
%   data        : [signals x samples]
%   fs          : sampling rate (Hz)
%   'Lags'      : lags in ms (default [4 20 40]), rounded to whole samples
%   'Breaks'    : first sample of each new segment; no pattern crosses a break
%                 or a run of missing samples (NaN)
%   'Progress'  : print one line per lag (default true)
%
% Outputs:
%   ordinal     : [signals x lags] Jensen-Shannon distance (0-1, base 2) between
%                 the frequencies of the order-3 ordinal patterns of
%                 x(t), x(t+lag), x(t+2 lag) and those of the same signal reversed.
%                 Any increasing transform of the signal leaves it unchanged.
%   moment      : [signals x lags] |mean(d^3)| / mean(d^2)^1.5 of the increments
%                 d = x(t+lag) - x(t). Depends on the amplitude distribution.
%   info        : .lags_samples, .lags_ms (after rounding), .n_patterns
%
% Neither can be negative, so noise alone gives a value above 0 that depends on
% the spectrum and the data length: compare with surrogates ('surrogates' in
% ascent_compute) and use the same length and sampling rate in every condition
% (for the same signals, the ordinal index at 4 ms is lower at 512 than at 256 Hz). The sign of a
% signal (arbitrary for an independent component) changes neither.
%
% References:
%   Zanin, M., Guntekin, B., Akturk, T., Hanoglu, L., & Papo, D. (2020). Time
%     irreversibility of resting-state activity in the healthy brain and
%     pathology. Front Physiol, 10, 1619.
%   Bandt, C., & Pompe, B. (2002). Permutation entropy: a natural complexity
%     measure for time series. Phys Rev Lett, 88, 174102.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

p = inputParser;
p.addParameter('Lags', [4 20 40], @(x) isnumeric(x) && ~isempty(x) && all(x(:) > 0));
p.addParameter('Breaks', [], @isnumeric);
p.addParameter('Progress', true, @(x) isscalar(x));
p.parse(varargin{:});
lagMs = double(p.Results.Lags(:).');
lags  = max(1, round(lagMs * fs / 1000));
if any(abs(lags - lagMs * fs / 1000) ./ (lagMs * fs / 1000) > .1)
    warning('compute_Irreversibility: at %g Hz, the lags %s ms become %s ms (whole samples).', ...
        fs, mat2str(lagMs), mat2str(round(1000 * lags / fs, 3, 'significant')));
end
if isvector(data), data = data(:).'; end
[X, dead] = prep_channels(double(data));
[nSig, N] = size(X);
% Missing samples (NaN) are left out, as breaks: filled in, a gap would be a
% straight line, which looks both correlated and irreversible
ok = all(isfinite(data(~dead,:)), 1);
[first, last] = segment_limits(N, p.Results.Breaks, ok);

nL = numel(lags);
ordinal = nan(nSig, nL); moment = ordinal;
info = struct('lags_samples', lags, 'lags_ms', 1000 * lags / fs, 'n_patterns', zeros(1, nL));
for k = 1:nL
    L  = lags(k);
    Pf = zeros(nSig, 8); Pb = Pf;            % pattern counts, forwards and backwards
    s2 = zeros(nSig, 1); s3 = s2; nd = 0; np = 0;
    for s = 1:numel(first)
        S = X(:, first(s):last(s)); n = size(S, 2);
        if n > L
            d  = S(:, 1+L:end) - S(:, 1:end-L);
            s2 = s2 + sum(d.^2, 2); s3 = s3 + sum(d.^3, 2); nd = nd + n - L;
        end
        if n > 2*L
            a = S(:, 1:end-2*L); b = S(:, 1+L:end-L); c = S(:, 1+2*L:end);
            % Ties follow the same rule in both directions, so that they do not
            % look irreversible
            Pf = Pf + tally(4*(a < b) + 2*(b < c) + (a < c));
            Pb = Pb + tally(4*(c < b) + 2*(b < a) + (c < a));
            np = np + n - 2*L;
        end
    end
    info.n_patterns(k) = np;
    if np == 0, continue, end
    P = Pf / np; Q = Pb / np; M = (P + Q) / 2;
    ordinal(:,k) = sqrt(max(0, .5 * (relent(P, M) + relent(Q, M))));
    moment(:,k)  = abs(s3 / nd) ./ (s2 / nd).^1.5;
    if p.Results.Progress
        fprintf('Irreversibility, lag %.3g ms (%d samples): mean ordinal distance %.4f\n', ...
            1000 * L / fs, L, mean(ordinal(~dead,k)));
    end
end
ordinal(dead,:) = NaN; moment(dead,:) = NaN;
end


function T = tally(code)
% Count of each code 0-7 per row
T = zeros(size(code,1), 8);
for j = 0:7, T(:,j+1) = sum(code == j, 2); end
end


function d = relent(P, M)
% Relative entropy per row, in bits; terms with P = 0 are 0
t = P .* log2(P ./ M);
t(P == 0) = 0;
d = sum(t, 2);
end
