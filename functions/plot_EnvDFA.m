function hFig = plot_EnvDFA(info, expo)
% plot_EnvDFA  Fluctuation curves of compute_EnvDFA, one panel per band: each
%   signal in grey, their mean in colour, and the range fitted shaded. The
%   dashed line has slope 0.5 (no long-range correlation). A curve that bends
%   inside the shaded range is poorly summarized by one exponent.
%
%   plot_EnvDFA(EEG.ascent.EnvDFA.info, EEG.ascent.EnvDFA.data.exponent)
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
nB = size(info.bands, 1);
hFig = figure('Color', 'w', 'InvertHardCopy', 'off', 'Name', 'Envelope DFA: fluctuation curves', ...
    'NumberTitle', 'off', 'Position', [100 100 max(420, 330*nB) 340]);
for b = 1:nB
    ax = subplot(1, nB, b, 'Parent', hFig);
    tw = info.window_s{b}; F = info.F{b};
    ok = any(isfinite(F), 1);
    title(ax, sprintf('%g-%g Hz', info.bands(b,:)));
    if isempty(tw) || ~any(ok), axis(ax, 'off'); continue, end
    tw = tw(ok); F = F(:, ok);
    set(ax, 'XScale', 'log', 'YScale', 'log', 'NextPlot', 'add', 'Box', 'off', 'TickDir', 'out', ...
        'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    yl = [min(F(:)) max(F(:))] .* [.8 1.25];
    fit = info.fit_s(b,:);
    if all(isfinite(fit))
        patch(ax, fit([1 2 2 1]), yl([1 1 2 2]), [.88 .92 .97], 'EdgeColor', 'none');
    end
    plot(ax, tw, F.', 'Color', [.72 .72 .72], 'LineWidth', .5);
    m = 10 .^ mean(log10(F), 1, 'omitnan');
    plot(ax, tw, m, '-o', 'Color', [.12 .37 .65], 'MarkerFaceColor', [.12 .37 .65], 'MarkerSize', 4, 'LineWidth', 1.5);
    i0 = 1; if all(isfinite(fit)), [~, i0] = min(abs(tw - fit(1))); end
    plot(ax, tw(i0:end), m(i0) * .85 * (tw(i0:end) / tw(i0)) .^ .5, 'k--');
    set(ax, 'XLim', tw([1 end]) .* [.9 1.1], 'YLim', yl, 'Layer', 'top');
    tk = [.5 1 2 5 10 20 50]; tk = tk(tk >= tw(1) & tk <= tw(end));
    set(ax, 'XTick', tk, 'XTickLabel', compose('%g', tk));
    xlabel(ax, 'Window length (s)');
    if b == 1, ylabel(ax, 'Fluctuation F (envelope / mean)'); end
    if all(isfinite(fit))
        title(ax, sprintf('%g-%g Hz, mean exponent %.2f', info.bands(b,:), mean(expo(:,b), 'omitnan')), 'Color', 'k');
    else
        title(ax, sprintf('%g-%g Hz, data too short to fit', info.bands(b,:)), 'Color', 'k');
    end
end
end
