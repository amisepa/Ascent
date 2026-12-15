function ascent_plot_multiscale(entropyData, chanlocs, entropyType, scales, opt)
% ascent_plot_multiscale  Entropy / complexity figures for Ascent.
%
% Called by ascent_plot; not intended for direct use. See ascent_plot for the
% public interface and for what opt carries. Handles every measure except the
% aperiodic ones (those go to ascent_plot_aperiodic).
%
% Four layouts, chosen from the shape of entropyData:
%   multiscale + multi-signal : heatmap with cluster overlay | per-cluster topo+curve
%   uniscale   + multi-signal : single topo
%   multiscale + one signal   : single curve
%   uniscale   + one signal   : scalar bar
%
% In ICA mode, topos are the average of the IC values (over the cluster's scales)
% weighted by the IC scalp maps (see ic_scalp_average), and chanlocs are the channels the decomposition ran on.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

isICA         = opt.isICA;
icawinv       = opt.icawinv;
clusterThresh = opt.clusterThresh;
dipfit        = opt.dipfit;
iclabel       = [];
if isfield(opt,'iclabel'), iclabel = opt.iclabel; end
if isfield(opt,'fontSize') && ~isempty(opt.fontSize), fs = opt.fontSize; else, fs = 9; end
lw            = max(1, fs/9);   % line widths grow with the font for small prints
% Frequencies kept at each scale (from ascent_compute), shown as "scale (Hz)"
sfq = [];
if isfield(opt,'scaleFreq') && isstruct(opt.scaleFreq) && ~isempty(opt.scaleFreq.hz) ...
        && size(opt.scaleFreq.hz,1) == size(entropyData,2)
    sfq = opt.scaleFreq;
end
scUnit = ''; if isfield(opt,'scaleUnit'), scUnit = opt.scaleUnit; end   % 'ms': time scales
xbase = ifelse(strcmp(scUnit, 'ms'), 'Time scale, ms', 'Scale');
xlab = ifelse(isempty(sfq), xbase, ifelse(isempty(sfq) || ~sfq.approx, ...
    [xbase ' (frequencies kept, Hz)'], [xbase ' (approx. upper frequency, Hz)']));

vlab = 'Entropy'; if isfield(opt,'valueLabel') && ~isempty(opt.valueLabel), vlab = opt.valueLabel; end

isTimeResolved = ndims(entropyData)==3;
if isTimeResolved
    entropyData = mean(entropyData,3,'omitnan');
end
multiscale = size(entropyData,2)>1;
if ~multiscale, entropyData(entropyData==0)=NaN; end

nChan     = size(entropyData,1);
multiChan = nChan>1;

if multiscale && multiChan
    % -------------------------------------------------------
    % Multiscale + multichannel: heatmap with the cluster outlines, plus
    % panels for each cluster (up to 3). Layout:
    %   one cluster, channels : heatmap left; topo top right, curve below it
    %   one cluster, ICs      : heatmap left; IC bar top right, curve | topo below it
    %   2-3 clusters          : heatmap left, one topo | curve row per cluster
    % -------------------------------------------------------

    finiteMask=isfinite(entropyData);
    if ~any(finiteMask(:))
        warning('ascent_plot: all values are NaN; nothing to plot.'); return
    end

    % Cluster detection (up to 3)
    [clusterMasks,nClusters,centroids,usedCluster] = ...
        find_entropy_clusters(entropyData, clusterThresh, 3);
    nShow   = min(nClusters,3);
    compact = nShow == 1;

    % ICLabel class and equivalent dipole of each IC (ICA only)
    icinfo = [];
    if isICA && (~isempty(iclabel) || ~isempty(dipfit))
        icinfo = ascent_ic_info(nChan, iclabel, dipfit, chanlocs, [], icawinv);
    end
    isBrainIC = [];
    if ~isempty(icinfo) && ~all(cellfun(@isempty, {icinfo.iclabel}))
        isBrainIC = strcmp({icinfo.iclabel}, 'Brain')';
    end

    % Shared cluster colours: used for both heatmap contours and curve plots.
    % Chosen to be visible on the dark parula heatmap AND on white axes.
    % No yellow (invisible on white) or blue (clashes with parula).
    clrCluster = {[1.00 0.35 0.10], ...   % C1: vermillion-orange
                  [0.12 0.78 0.35], ...   % C2: bright green
                  [0.82 0.15 0.82]};      % C3: magenta

    hFig2=figure('Color','w','InvertHardCopy','off',...
                 'Name','Multiscale entropy visualization',...
                 'Toolbar','none','Menu','none','NumberTitle','Off');
    try icadefs; set(hFig2,'color',BACKCOLOR); catch; end %#ok<NODEF>
    if compact
        % One cluster: a smaller figure, so the cluster panels do not leave
        % two empty rows
        if isICA, sz = [1000 600]; else, sz = [1000 540]; end
        set(hFig2,'Units','pixels'); p0 = get(hFig2,'Position');
        set(hFig2,'Position',[p0(1) max(40, p0(2)+p0(4)-sz(2)) sz]);
    end

    nScales = size(entropyData,2);
    xvals   = ifelse(isnumeric(scales), scales, 2:nScales+1);   % cell labels: mMSE, scales 2..S

    % Compact layouts use OuterPosition so that MATLAB fits tick labels, axis
    % labels and the colorbar inside each panel (subplot slots let a large font
    % run into the neighbouring panel)
    if compact
        ax_heat = axes(hFig2,'OuterPosition',[0 0 0.56 1]);
    else
        ax_heat = subplot(3,4,[1 2 5 6 9 10]);
    end
    imagesc(ax_heat,1:nScales,1:nChan,entropyData); axis(ax_heat,'tight');
    set(ax_heat,'TickDir','out','Box','off');   % box ticks would poke into the title
    ax_heat.TickLabelInterpreter='none';
    colormap(ax_heat,'parula');
    ch=colorbar(ax_heat); ch.Label.String=vlab;
    xlabel(ax_heat,ifelse(isempty(sfq),ifelse(strcmp(scUnit,'ms'),'Time scale, ms','Scales'),xlab));
    hasXYZ = isfield(chanlocs,'X') && any(arrayfun(@(c) ~isempty(c.X), chanlocs));
    ylabel(ax_heat,ifelse(isICA,'ICs',ifelse(hasXYZ,'EEG channels','Signals')));
    title(ax_heat,entropyType,'Interpreter','none');
    set(ax_heat,'FontSize',fs,'FontWeight','bold'); ch.FontSize=fs;
    set_heat_ticks(ax_heat, scales, nChan, isICA, chanlocs, fs, sfq);
    if ~compact   % subplot slots do not make room for long rotated tick labels
        drawnow;
        set(ax_heat, 'Units', 'normalized');
        ps = ax_heat.Position; ti = ax_heat.TightInset; need = ti(2) + 0.01;
        if ps(2) < need, ax_heat.Position = [ps(1) need ps(3) ps(4) - (need - ps(2))]; end
    end

    % Mark each cluster in the margins, never on the heatmap itself: a bar
    % above it over the cluster's scales, and a tick beside each member signal
    % (one lane per cluster). Rows are signals in list order, so a cluster's
    % members (a scalp region, see its topography) are rarely adjacent rows.
    if usedCluster
        mark_clusters(hFig2, ax_heat, ch, clusterMasks(:,:,1:nShow), clrCluster, entropyType, fs, lw);
    end

    % Shade scale extent on curves only when clusters differ meaningfully in
    % scale coverage -- compare first/last occupied scale per cluster,
    % tolerating up to 1-step differences from boundary effects.
    doShading = false;
    if usedCluster && nShow > 1
        sc_lo = zeros(1, nShow);
        sc_hi = zeros(1, nShow);
        for k = 1:nShow
            ii = find(any(clusterMasks(:,:,k), 1));
            sc_lo(k) = ii(1); sc_hi(k) = ii(end);
        end
        doShading = (range(sc_lo) > 1) || (range(sc_hi) > 1);
    end

    % Right-side subplot slot indices in the 3x4 grid (2-3 clusters)
    % Row 1: 3,4 | Row 2: 7,8 | Row 3: 11,12
    topoSlots  = [3  7  11];
    curveSlots = [4  8  12];
    unit = ifelse(isICA, 'ICs', 'ch');
    ic_idx_1 = [];   % cluster 1 members, for the ICLabel count
    curveAx = gobjects(0);

    for k = 1:ifelse(compact, 1, 3)
        if compact && ~isICA
            ax_topo  = axes(hFig2,'OuterPosition',[0.56 0.5 0.44 0.5]);
            ax_curve = axes(hFig2,'OuterPosition',[0.56 0   0.44 0.5]);
        elseif compact
            ax_bar   = axes(hFig2,'OuterPosition',[0.56 0.5 0.44 0.5]);
            ax_curve = axes(hFig2,'OuterPosition',[0.56 0   0.22 0.5]);
            ax_topo  = axes(hFig2,'OuterPosition',[0.78 0   0.22 0.5]);
        else
            ax_topo  = subplot(3,4, topoSlots(k));
            ax_curve = subplot(3,4, curveSlots(k));
            if k > nShow
                axis(ax_topo,'off'); axis(ax_curve,'off'); continue
            end
        end

        mask_k      = clusterMasks(:,:,k);
        scaleMask_k = any(mask_k,1);
        chanMask_k  = any(mask_k,2);
        topo_vals_k = mean(entropyData(:, scaleMask_k), 2, 'omitnan');
        curve_k     = mean(entropyData(chanMask_k, :), 1, 'omitnan');
        nCh_k = sum(chanMask_k);
        nSc_k = sum(scaleMask_k);
        pc_k  = centroids(k,1);
        ps_k  = centroids(k,2);
        % Scale numbers in the titles (mMSE gives band strings for scales 2..S),
        % with the frequencies kept as on the axis when known
        if isnumeric(scales), scNum = double(scales(:))'; else, scNum = 2:numel(scales)+1; end
        if ~isempty(sfq)
            scLabs = scale_freq_labels(scales, sfq);
        else
            scLabs = arrayfun(@(v) strtrim(sprintf('%g %s', v, scUnit)), scNum, 'UniformOutput', false);
        end
        scLabel_k = scLabs{ps_k};
        if isICA, sigName = sprintf('IC%d', pc_k); else, sigName = chanlocs(pc_k).labels; end
        sc_idx_k = find(scaleMask_k);
        if isempty(sc_idx_k)
            scRange = scLabel_k;
        else
            scRange = strtrim(sprintf('%g-%g %s', scNum(sc_idx_k(1)), scNum(sc_idx_k(end)), scUnit));
        end
        if k == 1, ic_idx_1 = find(chanMask_k); end

        % Console summary
        if usedCluster
            fprintf('Cluster %d: %d %s x %d scales  (centroid %s, scale %s)\n', ...
                    k, nCh_k, unit, nSc_k, sigName, scLabel_k);
        elseif k == 1
            fprintf('No cluster found - peak: %s, scale %s\n', sigName, scLabel_k);
        end

        % Panel titles: short in the compact layouts; two lines in the narrow
        % IC curve and topo panels
        if compact && isICA
            topoTitle = {'IC average on scalp', ['scales ' scRange]};
            if usedCluster
                curveTitle = {'Cluster mean', sprintf('(%d ICs)', nCh_k)};
            else
                curveTitle = {'Peak', sigName};
            end
        elseif compact
            topoTitle = sprintf('Scales %s, peak %s sc %s', scRange, sigName, scLabel_k);
            curveTitle = ifelse(usedCluster, sprintf('Cluster mean (%d ch)', nCh_k), ['Peak ' sigName]);
        else
            if usedCluster
                topoTitle = sprintf('Cluster %d  (%d %s x %d sc, %s sc %s)', k, nCh_k, unit, ...
                                    nSc_k, sigName, scLabel_k);
                curveTitle = sprintf('Cluster %d mean  (%d %s)', k, nCh_k, unit);
            else
                topoTitle  = sprintf('Peak  %s, sc %s', sigName, scLabel_k);
                curveTitle = 'Peak curve';
            end
        end

        % IC bar (one cluster, ICs)
        if compact && isICA
            bar(ax_bar, topo_vals_k, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none');
            hold(ax_bar,'on');
            if usedCluster
                bar(ax_bar, ic_idx_1, topo_vals_k(ic_idx_1), ...
                    'FaceColor', clrCluster{k}, 'EdgeColor', 'none');
            end
            bar(ax_bar, pc_k, topo_vals_k(pc_k), 'FaceColor', 'r', 'EdgeColor', 'none');
            if ~isempty(isBrainIC)   % dot above the ICs ICLabel classifies as brain
                ib = find(isBrainIC);
                plot(ax_bar, ib, topo_vals_k(ib) + 0.04*max(topo_vals_k), 'o', 'LineStyle', 'none', ...
                     'MarkerSize', 2.5*lw, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'none');
            end
            xlim(ax_bar, [0 nChan+1]);
            xlabel(ax_bar,'IC'); ylabel(ax_bar,vlab); box(ax_bar,'on');
            if usedCluster
                barTitle = sprintf('%d ICs x %d scales, peak %s sc %s', nCh_k, nSc_k, sigName, scLabel_k);
            else
                barTitle = sprintf('Peak %s, sc %s', sigName, scLabel_k);
            end
            if ~isempty(isBrainIC)
                if usedCluster
                    barTitle = {barTitle, sprintf('%s ICLabel brain: %d of %d', char(8226), ...
                                sum(isBrainIC(ic_idx_1)), nCh_k)};
                else
                    barTitle = {barTitle, sprintf('%s ICLabel brain: %d of %d ICs', char(8226), ...
                                sum(isBrainIC), nChan)};
                end
            end
            title(ax_bar, barTitle, 'Interpreter','none');
        end

        % Topo: channel entropy, or for ICs the average of all ICs weighted by
        % their scalp maps
        if isICA, tv = ic_scalp_average(topo_vals_k, icawinv); else, tv = topo_vals_k; end
        plot_topo(ax_topo, tv, chanlocs, max(7, round(7*lw)));
        title(ax_topo, topoTitle, 'Interpreter','none');

        % Curve
        hold(ax_curve,'on'); box(ax_curve,'on');
        if all(~isfinite(curve_k)), curve_k = nan(1,nScales); end
        if doShading && isnumeric(scales) && any(scaleMask_k)
            x_lo = xvals(find(scaleMask_k,1,'first'));
            x_hi = xvals(find(scaleMask_k,1,'last'));
            if x_lo == x_hi && numel(xvals) > 1   % one scale: a band one scale step wide
                h = min(diff(xvals(:)')) / 2; x_lo = x_lo - h; x_hi = x_hi + h;
            end
            finC = curve_k(isfinite(curve_k));
            if ~isempty(finC)
                yl_pre = [min(finC)*0.95 max(finC)*1.05];
                if yl_pre(1)==yl_pre(2), yl_pre = yl_pre+[-0.1 0.1]; end
                patch(ax_curve,[x_lo x_hi x_hi x_lo],...
                      [yl_pre(1) yl_pre(1) yl_pre(2) yl_pre(2)],...
                      clrCluster{k},'FaceAlpha',0.15,'EdgeColor','none');
            end
        end
        plot(ax_curve, xvals, curve_k, 'LineWidth', 2*lw, 'Color', clrCluster{k});
        curveAx(end+1) = ax_curve; %#ok<AGROW>
        xlim(ax_curve,[xvals(1) xvals(end)]);
        xlabel(ax_curve,xlab); ylabel(ax_curve,vlab);
        set_freq_ticks(ax_curve, xvals, scales, sfq, fs);
        title(ax_curve, curveTitle, 'Interpreter','none');
    end

    colormap(hFig2,parula);
    set(findall(hFig2,'type','axes'),'FontSize',fs,'FontWeight','bold', ...
        'TitleFontSizeMultiplier',1,'LabelFontSizeMultiplier',1);
    set(findall(hFig2,'type','colorbar'),'FontSize',fs);
    ch.Label.FontSize = fs; ch.Label.FontWeight = 'bold';
    if ~compact && ~isempty(curveAx)   % keep the bottom curve's labels in the figure
        drawnow;
        set(curveAx, 'Units', 'normalized');
        for a = curveAx
            ps = a.Position; need = a.TightInset(2) + 0.01;
            if ps(2) < need, a.Position = [ps(1) need ps(3) ps(4) - (need - ps(2))]; end
        end
    end

    % Dipole sources + entropy by region (ICA + dipfit only)
    if isICA && ~isempty(dipfit)
        ascent_plot_dipoles(entropyData, icinfo, dipfit, entropyType, fs, xvals, [], xbase);
    end

elseif ~multiscale && multiChan
    % Uniscale topo
    hFig3=figure('Color','w','InvertHardCopy','off',...
                 'Name','Uniscale entropy visualization',...
                 'Toolbar','none','Menu','none','NumberTitle','Off');
    try icadefs; set(hFig3,'color',BACKCOLOR); catch; end %#ok<NODEF>
    vals=entropyData(:); finiteVals=vals(isfinite(vals));
    ax_uni=axes(hFig3);
    if isempty(finiteVals)
        axis(ax_uni,'off');
        text(0.5,0.5,'No finite values to plot','Parent',ax_uni,...
             'HorizontalAlignment','center','VerticalAlignment','middle','FontWeight','bold');
    else
        if isICA
            bp_vals=ic_scalp_average(vals, icawinv); finBP=bp_vals(isfinite(bp_vals));
            axes(ax_uni); ascent_topo(bp_vals,chanlocs,'emarker',{'.','k',15,1},'electrodes','labels'); %#ok<LAXES>
            if min(finBP)<max(finBP), clim(ax_uni,[min(finBP)*0.95 max(finBP)*1.05]); end
            title(ax_uni,{entropyType, 'average of the ICs, weighted by their scalp maps'},'Interpreter','none');
        else
            axes(ax_uni); ascent_topo(vals,chanlocs,'emarker',{'.','k',15,1},'electrodes','labels'); %#ok<LAXES>
            if min(finiteVals)<max(finiteVals)
                clim(ax_uni,[min(finiteVals)*0.95 max(finiteVals)*1.05]);
            end
            title(ax_uni,entropyType,'Interpreter','none');
        end
        colormap(hFig3,parula);
        c=colorbar(ax_uni);
        c.Label.String=vlab; c.Label.FontSize=fs+2; c.Label.FontWeight='bold';
    end
    set(findall(hFig3,'type','axes'),'FontSize',fs+1,'FontWeight','bold');

    % Equivalent dipoles colored by the measure (ICA + dipfit only)
    if isICA && ~isempty(dipfit)
        ascent_plot_dipoles(entropyData(:), ascent_ic_info(nChan, iclabel, dipfit, chanlocs, [], icawinv), ...
            dipfit, entropyType, fs);
    end

elseif multiscale && ~multiChan
    % Single channel/IC curve
    hFig4=figure('Color','w','InvertHardCopy','off',...
                 'Name',entropyType,'Toolbar','none','Menu','none','NumberTitle','Off');
    try icadefs; set(hFig4,'color',BACKCOLOR); catch; end %#ok<NODEF>
    ax_s=axes(hFig4);
    xvals = ifelse(isnumeric(scales), scales, 2:numel(scales)+1);   % cell labels: mMSE, scales 2..S
    plot(ax_s,xvals,entropyData,'LineWidth',2*lw);
    xlabel(ax_s,xlab); ylabel(ax_s,vlab);
    title(ax_s,entropyType,'Interpreter','none');
    axis(ax_s,'tight');
    set(findall(hFig4,'type','axes'),'FontSize',fs+1,'FontWeight','bold');
    set_freq_ticks(ax_s, xvals, scales, sfq, fs+1);

elseif ~multiscale && ~multiChan
    % Scalar
    hFig5=figure('Color','w','InvertHardCopy','off','Name',entropyType,...
                 'Toolbar','none','Menu','none','NumberTitle','Off','Position',[200 200 400 300]);
    try icadefs; set(hFig5,'color',BACKCOLOR); catch; end %#ok<NODEF>
    val=entropyData(isfinite(entropyData)); ax_sc=axes(hFig5);
    if isempty(val)
        axis(ax_sc,'off');
        text(0.5,0.5,sprintf('%s = NaN',entropyType),'Parent',ax_sc,...
             'HorizontalAlignment','center','VerticalAlignment','middle',...
             'FontSize',14,'FontWeight','bold','Interpreter','none');
    else
        bar(ax_sc,1,val,0.4,'FaceColor',[0.18 0.45 0.87],'EdgeColor','none');
        set(ax_sc,'XTick',1,'XTickLabel',{entropyType},'TickDir','out','TickLabelInterpreter','none');
        ylabel(ax_sc,vlab);
        title(ax_sc,sprintf('%s = %.4f',entropyType,val),'Interpreter','none','FontSize',13,'FontWeight','bold');
        ylim(ax_sc,[min(0,val*1.2) max(0,val*1.2)]);
        box(ax_sc,'on');
        if val<0
            text(1,val*0.5,'negative entropy is valid','Parent',ax_sc,...
                 'HorizontalAlignment','center','FontSize',9,'Color',[0.5 0.5 0.5],'Interpreter','none');
        end
    end
    set(findall(hFig5,'type','axes'),'FontSize',fs+1,'FontWeight','bold');

else
    error('ascent_plot: data format not recognized.')
end
end


%% Cluster detection (scale-first, channel-order agnostic)
function [clusterMasks, nClusters, centroids, usedCluster] = ...
        find_entropy_clusters(data, thresh_pct, maxClusters)
% find_entropy_clusters  Scale-first, channel-order-agnostic clustering.
%
% Strategy (avoids 2-D row-adjacency bias from arbitrary channel ordering):
%   1. Compute per-scale mean entropy across channels -> [1 x nScale] summary.
%   2. Threshold the summary at thresh_pct of all finite data values.
%   3. Find contiguous hot scale-ranges by 1-D connected components
%      (no channel dimension involved => no ordering bias), and merge two
%      ranges separated by a short dip (up to max(2, 10% of the scales))
%      that stays above the median scale.
%   4. For each scale-range: include channels whose mean entropy in that
%      range exceeds the threshold, evaluated independently per channel.
%   5. Sort resulting blobs by summed entropy mass; return top maxClusters.
%
% Falls back to the global peak cell when no valid blob is found
% (usedCluster = false).
%
% Outputs
%   clusterMasks  [nChan x nScale x nFound] logical
%   nClusters     number of blobs returned (always >= 1)
%   centroids     [nClusters x 2]  [peak signal, peak scale], both inside the cluster
%   usedCluster   true when at least one real cluster was found

if nargin < 3, maxClusters = 3; end
[nChan, nScale] = size(data);
finiteMask      = isfinite(data);

% --- Fallback: global peak cell ---
tmp = data; tmp(~finiteMask) = -Inf;
[~, li] = max(tmp(:));
[peak_ch, peak_sc] = ind2sub([nChan nScale], li);
fallback = false(nChan, nScale);
fallback(peak_ch, peak_sc) = true;
clusterMasks = false(nChan, nScale, 1);
clusterMasks(:,:,1) = fallback;
nClusters = 1; centroids = [peak_ch peak_sc]; usedCluster = false;

if sum(finiteMask(:)) < 3, return; end

% Two separate thresholds, each relative to its own distribution:
%   thresh_scale  applied to the per-scale channel mean  -> selects hot scales
%   thresh_chan   applied to per-channel scale-range mean -> selects channels
% Using the mean's own distribution prevents the aggregation from always
% falling below a cell-level percentile (which would leave hot_scales empty).
scale_mean   = mean(data, 1, 'omitnan');                          % [1 x nScale]
thresh_scale = prctile(scale_mean(isfinite(scale_mean)), thresh_pct * 100);
thresh_chan  = prctile(data(finiteMask),                  thresh_pct * 100);

% --- Step 1: per-scale summary ---
hot_scales = scale_mean >= thresh_scale;   % [1 x nScale] logical

if ~any(hot_scales), return; end

% --- Step 2: 1-D connected scale-range segments ---
changes = diff([0 hot_scales 0]);
starts  = find(changes ==  1);
ends    = find(changes == -1) - 1;   % inclusive end
% Merge runs split by a short dip that stays above the median scale: on a
% plateau the percentile cut falls within noise (e.g. mMSE of the sample at
% scales 17-30 spans .02, and scales 17, 18 and 20 passed while 19 did not)
maxGap = max(2, round(0.1 * nScale));
medSc  = median(scale_mean(isfinite(scale_mean)));
r = 1;
while r < numel(starts)
    gap = ends(r)+1 : starts(r+1)-1;
    if numel(gap) <= maxGap && all(scale_mean(gap) >= medSc)
        ends(r) = ends(r+1); starts(r+1) = []; ends(r+1) = [];
    else
        r = r + 1;
    end
end
nRuns   = numel(starts);
if nRuns == 0, return; end

% --- Step 3: build per-segment channel masks and compute mass ---
blobMasks  = {};
blobMasses = [];
for r = 1:nRuns
    sc_idx = starts(r):ends(r);

    % Channel membership: mean entropy over this scale range >= cell threshold,
    % evaluated independently per channel (no channel-ordering bias)
    chan_mean = mean(data(:, sc_idx), 2, 'omitnan');   % [nChan x 1]
    chan_in   = chan_mean >= thresh_chan;
    if ~any(chan_in)
        % Fallback: include any channel with finite values in this range
        chan_in = any(finiteMask(:, sc_idx), 2);
    end
    if ~any(chan_in), continue; end

    mk = false(nChan, nScale);
    mk(chan_in, sc_idx) = true;
    mk = mk & finiteMask;
    if sum(mk(:)) < 3, continue; end

    blobMasks{end+1}  = mk; %#ok<AGROW>
    blobMasses(end+1) = sum(data(mk), 'omitnan'); %#ok<AGROW>
end

if isempty(blobMasks), return; end

% --- Step 4: sort by mass, keep top maxClusters ---
[~, order] = sort(blobMasses, 'descend');
nFound      = min(numel(order), maxClusters);
clusterMasks = false(nChan, nScale, nFound);
centroids    = zeros(nFound, 2);
usedCluster  = true;

for k = 1:nFound
    mk = blobMasks{order(k)};
    clusterMasks(:,:,k) = mk;

    % Peak signal = member with the highest mean over the cluster's scales;
    % peak scale = cluster scale with the highest mean over its members (both
    % inside the cluster: the peak of all scales could lie outside it)
    chan_in  = find(any(mk, 2));
    scale_in = find(any(mk, 1));
    [~, pc] = max(mean(data(chan_in, scale_in), 2, 'omitnan'));
    [~, ps] = max(mean(data(chan_in, scale_in), 1, 'omitnan'));
    centroids(k,:) = [chan_in(pc), scale_in(ps)];
end
nClusters = nFound;
end


%% Cluster marks in the heatmap's margins
function mark_clusters(hFig, ax, cb, masks, clr, ttl, fs, lw)
% A bar above the heatmap over each cluster's scales, and a tick beside each
% member row, one lane per cluster; the heatmap and its colorbar keep their
% data and are only moved to make room. The title goes above the bars.
nK = size(masks, 3);
drawnow;
set([ax cb], 'Units', 'normalized');
fp  = getpixelposition(hFig);
lnW = 7 * lw / fp(3); lnH = 7 * lw / fp(4);   % one lane, figure units
gW  = 3 / fp(3);      gH  = 3 / fp(4);         % gaps
hp  = ax.Position; cp = cb.Position;
side = nK * lnW + gW; top = nK * lnH + gH;
ax.Position = [hp(1), hp(2), hp(3) - side, hp(4) - top];
cb.Position = [cp(1), cp(2), cp(3), cp(4) - top];   % stays where it was, as tall as the heatmap
hp = ax.Position;
axT = axes(hFig, 'Position', [hp(1), hp(2) + hp(4) + gH, hp(3), nK * lnH], ...
    'XLim', ax.XLim, 'YLim', [0 nK], 'YDir', 'reverse', 'Visible', 'off', 'HitTest', 'off');
axS = axes(hFig, 'Position', [hp(1) + hp(3) + gW, hp(2), nK * lnW, hp(4)], ...
    'XLim', [0 nK], 'YLim', ax.YLim, 'YDir', ax.YDir, 'Visible', 'off', 'HitTest', 'off');
for k = 1:nK
    cc = find(any(masks(:,:,k), 1));
    patch(axT, [cc(1) cc(end)+1 cc(end)+1 cc(1)] - 0.5, [k-0.85 k-0.85 k-0.15 k-0.15], ...
        clr{k}, 'EdgeColor', 'none');
    rr = find(any(masks(:,:,k), 2))';
    X = repmat([k-0.85; k-0.15; k-0.15; k-0.85], 1, numel(rr));
    Y = [rr - 0.4; rr - 0.4; rr + 0.4; rr + 0.4];
    patch(axS, X, Y, clr{k}, 'EdgeColor', 'none');
end
title(ax, '');
tl = title(axT, ttl, 'Interpreter', 'none', 'FontSize', fs, 'FontWeight', 'bold');
tl.Visible = 'on';
set(hFig, 'CurrentAxes', ax);
end


%% Heatmap ticks
function set_heat_ticks(ax, scales, nChan, isICA, chanlocs, fs, sfq)
% As many tick labels as fit the axes at font size fs (points): at most 20
% signal labels, and round scale values with the first scale added.
drawnow;
pp  = getpixelposition(ax);
ptx = fs*96/72;                                   % font height in pixels
if isICA, ylab = arrayfun(@(x) sprintf('IC%d',x), 1:nChan, 'UniformOutput', false);
else,     ylab = {chanlocs.labels};
end
nY = max(2, min([20, nChan, floor(pp(4)/(1.6*ptx))]));
yt = unique(round(linspace(1, nChan, nY)));
set(ax,'YTick',yt,'YTickLabel',ylab(yt));

if ~isempty(sfq)
    set_freq_ticks(ax, 1:numel(scales), scales, sfq, fs);
    return
end
nS = numel(scales);
if iscell(scales) || nS < 2 || any(diff(double(scales(:))) <= 0)
    xl = scales; if ~iscell(xl), xl = arrayfun(@num2str, xl, 'UniformOutput', false); end
    xt = 1:nS; if nS > 30, xt = round(linspace(1,nS,20)); end
    set(ax,'XTick',xt,'XTickLabel',xl(xt),'XTickLabelRotation',45);
    return
end
sv   = double(scales(:)');
maxX = max(3, floor(pp(3)/(2.5*ptx)));
for step = [1 2 5 10 20 25 50 100 200 500 1000]
    tv = step*ceil(sv(1)/step) : step : sv(end);
    if numel(tv) <= maxX, break; end
end
if isempty(tv) || tv(1) - sv(1) >= step/2, tv = [sv(1) tv]; end
set(ax,'XTick',interp1(sv, 1:nS, tv),'XTickLabel',arrayfun(@num2str, tv, 'UniformOutput', false), ...
    'XTickLabelRotation',0);
end


%% "scale (Hz)" tick labels
function set_freq_ticks(ax, xpos, scales, sfq, fs)
% xpos: x position of each scale on this axes. Labels read "2 (<=64)" for a
% low-pass upper limit, "2 (40.5-67.2)" for a band, "2 (~64)" when approximate.
if isempty(sfq), return, end
lab = scale_freq_labels(scales, sfq);
pp  = getpixelposition(ax);
% Every step-th scale, so that labels are evenly spaced; 45-degree labels need
% about 1.4 font heights each, plus a gap
nT  = max(3, floor(pp(3)/(2.2*fs*96/72)));
n   = numel(lab);
for step = [1 2 3 4 5 10 15 20 25 50 100]
    xt = 1:step:n;
    if numel(xt) <= nT, break; end
end
set(ax, 'XTick', xpos(xt), 'XTickLabel', lab(xt), 'XTickLabelRotation', 45, ...
    'TickLabelInterpreter', 'none');
end

function lab = scale_freq_labels(scales, sfq)
n = size(sfq.hz, 1);
if isnumeric(scales), sv = double(scales(:)); else, sv = (2:n+1)'; end   % mMSE: scales 2..S
lab = cell(1, n);
for k = 1:n
    if size(sfq.hz, 2) == 2
        hz = sprintf('%.3g-%.3g', sfq.hz(k,1), sfq.hz(k,2));
    elseif sfq.approx
        hz = sprintf('~%.3g', sfq.hz(k));
    else
        hz = sprintf('%s%.3g', char(8804), sfq.hz(k));
    end
    lab{k} = sprintf('%g (%s)', sv(k), hz);
end
end


%% Topography for one cluster panel
function plot_topo(ax, vals, chanlocs, ems)
fin = vals(isfinite(vals));
if isempty(fin)
    axis(ax,'off');
    text(0.5,0.5,'No finite values','Parent',ax,...
         'HorizontalAlignment','center','VerticalAlignment','middle');
    return
end
try
    axes(ax); %#ok<LAXES>
    ascent_topo(vals, chanlocs, 'emarker', {'.','k',ems,1}, 'electrodes','on');
    if min(fin) < max(fin), clim(ax,[min(fin) max(fin)]); end
    colormap(ax,'parula');
catch
    bar(ax, vals); box(ax,'on'); ylabel(ax,'Entropy');
end
end


%% Local helpers
function out = ifelse(cond,a,b)
if cond, out=a; else, out=b; end
end
