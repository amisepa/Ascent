function hFig = plot_Attractor(X, fs, varargin)
% plot_Attractor  Delay-embedding "clouds" (attractor plots): x(t), x(t+tau) and
%   x(t+2 tau) in 3-D, one row per delay, each beside a surrogate with the same
%   power spectrum, on the same axes.
%
%   plot_Attractor(X, fs)
%   plot_Attractor(X, fs, 'Delays', [4 25], 'Labels', {'Oz'}, 'Seconds', 10)
%
% The trajectory (blue for the data, grey for the surrogate) is drawn inside the
% covariance ellipsoid (2 SD), whose axis ratio (shortest / longest, see
% compute_Attractor) is in the title. The view is side-on to the diagonal
% x(t) = x(t+tau) = x(t+2 tau), along which slow activity stretches the cloud;
% rotate it with the mouse. Whatever the two clouds of a pair share comes from the spectrum: flat
% clouds where slow activity dominates, a loop where one rhythm dominates (alpha
% at about 25 ms). Only what differs between them, e.g. asymmetric waveforms or
% bursts, goes beyond it. To compare conditions or groups, pass their signals as
% rows of X with labels (same sampling rate).
%
% Inputs:
%   X           : [signals x samples] (up to 3 signals per figure; more give
%                 more figures), or a cell array of signals of any lengths,
%                 e.g. {x_closed, x_open}
%   fs          : sampling rate (Hz)
%   'Delays'    : tau in ms (default [4 25]), rounded to whole samples
%   'Labels'    : name of each signal (default 'Signal 1', ...)
%   'Seconds'   : length of data plotted (default 10)
%   'Start'     : start of the data plotted, in s from the first sample
%                 (default: start of the longest continuous segment)
%   'Surrogate' : true (default) plots each signal after rank transform to a
%                 Gaussian distribution, beside one 'gaussphase' surrogate (same
%                 spectrum and distribution, see compute_surrogates); false
%                 plots the z-scored signal alone
%   'Breaks'    : first sample of each new segment; the data plotted stay
%                 within one segment, without missing samples
%
% Output: hFig, the figure handles.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

p = inputParser;
p.addParameter('Delays', [4 25], @(x) isnumeric(x) && ~isempty(x) && all(x(:) > 0));
p.addParameter('Labels', {}, @(x) iscell(x) || isstring(x) || ischar(x));
p.addParameter('Seconds', 10, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('Start', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x >= 0));
p.addParameter('Surrogate', true, @(x) isscalar(x));
p.addParameter('Breaks', [], @isnumeric);
p.parse(varargin{:});
o = p.Results;
if iscell(X)          % signals of different lengths: padded with missing samples
    n = max(cellfun(@numel, X)); Y = nan(numel(X), n);
    for k = 1:numel(X), Y(k, 1:numel(X{k})) = double(X{k}(:).'); end
    X = Y;
end
if isvector(X), X = X(:).'; end
X = double(X);
[nSig, N] = size(X);
labels = cellstr(o.Labels);
if numel(labels) < nSig, labels = [labels(:).' compose('Signal %d', numel(labels)+1:nSig)]; end
taus = max(1, round(double(o.Delays(:).') * fs / 1000));
nT = numel(taus);

% Data plotted: one stretch without breaks or missing samples
[first, last] = segment_limits(N, o.Breaks, all(isfinite(X), 1));
if isempty(o.Start)
    [~, s] = max(last - first); i0 = first(s);
else
    i0 = round(o.Start * fs) + 1;
    s = find(first <= i0 & last >= i0, 1);
    if isempty(s), error('plot_Attractor: ''Start'' falls on a break or on missing samples.'); end
end
nw = min(round(o.Seconds * fs), last(s) - i0 + 1);
if nw <= 2 * max(taus) + 10, error('plot_Attractor: too few samples to embed at these delays.'); end
W = X(:, i0:i0+nw-1);

if o.Surrogate
    W = W(:, surrogate_segment(W));               % matching ends for the FFT
    [S, si] = compute_surrogates(W, 'Method', 'gaussphase', 'N', 1, 'Seed', 1);
    D = si.tested; S = S(:,:,1);
    note = ['Left: data after rank transform to a Gaussian distribution. Right: a surrogate with the same ' ...
        'spectrum and distribution. What the two clouds share comes from the spectrum.'];
else
    D = (W - mean(W, 2)) ./ std(W, 0, 2); S = [];
    note = 'z-scored data.';
end
note = sprintf('%s %.3g s from %.3g s. Ellipsoid: covariance, 2 SD.', note, size(D,2) / fs, (i0 - 1) / fs);
nPer = 3; nCol = 1 + o.Surrogate;
hFig = gobjects(0);
for f0 = 1:nPer:nSig
    sig = f0:min(nSig, f0 + nPer - 1);
    h = figure('Color', 'w', 'InvertHardCopy', 'off', 'Name', 'Attractor (delay embedding)', 'NumberTitle', 'off', ...
        'Position', [80 80 min(1800, 330 * nCol * numel(sig)) min(950, 310 * nT + 90)]);
    tl = tiledlayout(h, nT, nCol * numel(sig), 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:nT
        L = taus(k); tauLab = sprintf('%.3g ms', 1000 * L / fs);
        for j = 1:numel(sig)
            c = sig(j);
            P = {embed(D(c,:), L)};
            if o.Surrogate, P{2} = embed(S(c,:), L); end
            lim = 1.05 * max(cellfun(@(q) max(abs(q(:))), P));
            for q = 1:nCol
                ax = nexttile(tl);
                if ~all(isfinite(P{q}(:))) || ~(lim > 0)
                    axis(ax, 'off'); title(ax, sprintf('%s: no data', labels{c}), 'Interpreter', 'none'); continue
                end
                r = cloud(ax, P{q}, lim, q);
                if q == 1, title(ax, sprintf('%s, \\tau = %s: ratio %.3f', labels{c}, tauLab, r), 'Interpreter', 'tex');
                else,      title(ax, sprintf('Surrogate: ratio %.3f', r));
                end
                xlabel(ax, 'x(t)'); ylabel(ax, 'x(t+\tau)'); zlabel(ax, 'x(t+2\tau)');
            end
        end
    end
    title(tl, 'Delay embedding', 'FontWeight', 'bold');
    xlabel(tl, note, 'FontSize', 9);
    rotate3d(h, 'on');
    hFig(end+1) = h; %#ok<AGROW>
end
end


function P = embed(x, L)
m = numel(x) - 2*L;
P = [x(1:m); x(1+L:m+L); x(1+2*L:m+2*L)].';
end


function r = cloud(ax, P, lim, q)
% Trajectory and the 2-SD covariance ellipsoid
col = {[.12 .37 .65 .35], [.35 .35 .35 .35]};
plot3(ax, P(:,1), P(:,2), P(:,3), '-', 'Color', col{q}, 'LineWidth', .4);
hold(ax, 'on');
C = cov(P); [V, E] = eig((C + C.') / 2); e = max(diag(E), 0);
r = sqrt(min(e) / max(e));
[sx, sy, sz] = sphere(24);
Q = 2 * V * diag(sqrt(e)) * [sx(:) sy(:) sz(:)].' + mean(P, 1).';
surf(ax, reshape(Q(1,:), size(sx)), reshape(Q(2,:), size(sx)), reshape(Q(3,:), size(sx)), ...
    'FaceColor', [.4 .4 .4], 'FaceAlpha', .06, 'EdgeColor', [.4 .4 .4], 'EdgeAlpha', .12);
hold(ax, 'off');
axis(ax, 'equal'); set(ax, 'XLim', [-lim lim], 'YLim', [-lim lim], 'ZLim', [-lim lim], ...
    'XTick', [], 'YTick', [], 'ZTick', [], 'Box', 'off');
grid(ax, 'on'); view(ax, [-1.115 .816 .45]);   % side-on to the diagonal
end
