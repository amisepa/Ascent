function [ratio, info] = compute_Attractor(data, fs, varargin)
% compute_Attractor  Shape of the delay-embedding "cloud" of each signal: the
%   points x(t), x(t+tau), x(t+2 tau), and the axes of their covariance ellipsoid.
%
%   [ratio, info] = compute_Attractor(data, fs, 'Delays', [4 25])
%
% Plotting a signal against delayed copies of itself (Takens 1981) draws a cloud
% that changes with the state: flat at short delays when slow activity dominates,
% a loop when one rhythm dominates (e.g., alpha at a quarter of its cycle, about
% 25 ms). Eagleman et al. (2018, 2019) summarized the cloud by the ratio of the
% shortest to the longest axis of an ellipsoid around it, which fell at loss of
% consciousness under anaesthesia.
%
% What the ratio measures: the covariance of the cloud holds the autocorrelation
% r of the signal at tau and 2 tau, so the ratio is fixed by the power spectrum.
% With a = r(tau) and b = r(2 tau), the eigenvalues are 1 - b and
% (2 + b +/- sqrt(b^2 + 8 a^2)) / 2. At short delays it rises with the share of
% fast activity, including muscle. It is a compact description of the spectrum,
% not evidence of chaos or of an attractor: a surrogate with the same spectrum
% gives the same ratio (see plot_Attractor). This uses the covariance ellipsoid,
% not the smallest enclosing one of the papers, which rests on a few extreme
% points (one 10-SD sample multiplied it by 3.9 on a test recording).
%
% Inputs:
%   data        : [signals x samples]
%   fs          : sampling rate (Hz)
%   'Delays'    : tau in ms (default [4 25]), rounded to whole samples
%   'Breaks'    : first sample of each new segment; no point crosses a break or
%                 a run of missing samples (NaN)
%   'Progress'  : print one line per delay (default true)
%
% Outputs:
%   ratio       : [signals x delays] sqrt(shortest / longest axis variance) of
%                 the covariance ellipsoid, 0 (flat) to 1 (round). Does not
%                 depend on the sign or scale of the signal.
%   info        : .delays_samples, .delays_ms (after rounding), .eigenvalues
%                 [signals x 3 x delays] (descending, of the z-scored signal),
%                 .n_points [1 x delays]
%
% References:
%   Takens, F. (1981). Detecting strange attractors in turbulence. Lecture Notes
%     in Mathematics, 898, 366-381.
%   Eagleman, S. L., Vaughn, D. A., Drover, D. R., Drover, C. M., Cohen, M. S.,
%     Ouellette, N. T., & MacIver, M. B. (2018). Do complexity measures of
%     frontal EEG distinguish loss of consciousness in geriatric patients under
%     anesthesia? Frontiers in Neuroscience, 12, 645.
%   Eagleman, S. L., Chander, D., Reynolds, C., Ouellette, N. T., & MacIver,
%     M. B. (2019). Nonlinear dynamics captures brain states at different levels
%     of consciousness in patients anesthetized with propofol. PLoS ONE, 14(10),
%     e0223921.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

p = inputParser;
p.addParameter('Delays', [4 25], @(x) isnumeric(x) && ~isempty(x) && all(x(:) > 0));
p.addParameter('Breaks', [], @isnumeric);
p.addParameter('Progress', true, @(x) isscalar(x));
p.parse(varargin{:});
tauMs = double(p.Results.Delays(:).');
taus  = max(1, round(tauMs * fs / 1000));
if any(abs(taus - tauMs * fs / 1000) ./ (tauMs * fs / 1000) > .1)
    warning('compute_Attractor: at %g Hz, the delays %s ms become %s ms (whole samples).', ...
        fs, mat2str(tauMs), mat2str(round(1000 * taus / fs, 3, 'significant')));
end
if isvector(data), data = data(:).'; end
[X, dead] = prep_channels(double(data));
[nSig, N] = size(X);
ok = all(isfinite(data(~dead,:)), 1);        % missing samples are breaks
[first, last] = segment_limits(N, p.Results.Breaks, ok);

nT = numel(taus);
ratio = nan(nSig, nT);
info = struct('delays_samples', taus, 'delays_ms', 1000 * taus / fs, ...
    'eigenvalues', nan(nSig, 3, nT), 'n_points', zeros(1, nT));
pairs = [1 1; 2 2; 3 3; 1 2; 1 3; 2 3];
for k = 1:nT
    L = taus(k);
    S1 = zeros(nSig, 3); S2 = zeros(nSig, 6); n = 0;    % sums and cross-products
    for s = 1:numel(first)
        Z = X(:, first(s):last(s)); m = size(Z, 2) - 2*L;
        if m < 1, continue, end
        V = {Z(:, 1:m), Z(:, 1+L:m+L), Z(:, 1+2*L:m+2*L)};
        for j = 1:3, S1(:,j) = S1(:,j) + sum(V{j}, 2); end
        for j = 1:6, S2(:,j) = S2(:,j) + sum(V{pairs(j,1)} .* V{pairs(j,2)}, 2); end
        n = n + m;
    end
    info.n_points(k) = n;
    if n < 10, continue, end
    mu = S1 / n;
    for c = find(~dead).'
        C = zeros(3);
        for j = 1:6
            C(pairs(j,1), pairs(j,2)) = S2(c,j) / n - mu(c,pairs(j,1)) * mu(c,pairs(j,2));
        end
        C = C + triu(C, 1).';
        e = sort(eig((C + C.') / 2), 'descend');
        info.eigenvalues(c,:,k) = e;
        ratio(c,k) = sqrt(max(e(3), 0) / e(1));
    end
    if p.Results.Progress
        fprintf('Attractor, delay %.3g ms (%d samples): mean axis ratio %.3f\n', ...
            1000 * L / fs, L, mean(ratio(~dead,k)));
    end
end
end
