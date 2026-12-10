function ascent_topo(vals, chanlocs, varargin)
% ascent_topo  Scalp map of one value per signal, or a bar chart when the
%   signals have no locations (source or ROI time series, ECG, etc.).
%   Takes the same arguments as topoplot. The bars are colored with the
%   current colormap like the map, so clim and colorbar work the same way.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
if isfield(chanlocs,'X') && any(arrayfun(@(c) ~isempty(c.X), chanlocs))
    topoplot(vals, chanlocs, varargin{:});
    return
end
vals = double(vals(:));
b = bar(vals, 'FaceColor', 'flat', 'EdgeColor', 'none');
b.CData = vals;
labels = {chanlocs.labels};
ax = gca;
if numel(labels) == numel(vals)
    set(ax, 'XTick', 1:numel(vals), 'XTickLabel', labels, 'TickLabelInterpreter', 'none');
    if numel(vals) > 8, xtickangle(ax, 90); end
end
fin = vals(isfinite(vals));
if ~isempty(fin) && min(fin) < max(fin)
    pad = 0.05 * (max(fin) - min(fin));
    ylim(ax, [min(fin) - pad, max(fin) + pad]);   % values such as entropy sit far from 0
end
xlim(ax, [0.4 numel(vals) + 0.6]);
set(ax, 'TickDir', 'out'); box(ax, 'off');
end
