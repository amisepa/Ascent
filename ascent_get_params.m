function [p, EEG] = ascent_get_params(EEG, varargin)
% ascent_get_params - Parse inputs and apply defaults for ascent_compute.
%
% Called internally by ascent_compute. Not intended for direct use.
% Handles three input paths:
%   1) GUI mode   : launches ascent_compute_gui, unpacks outputs and
%                   aperiodic GUI struct into p
%   2) Name-value : parses varargin key-value pairs into p
%   3) Defaults   : fills any remaining empty fields with the values below
%
% INPUTS:
%   EEG      - EEGLAB EEG structure (required for GUI and channel defaults)
%   varargin - name-value pairs (empty triggers GUI mode)
%
% OUTPUT:
%   p   - parameter struct. Returns [] if the user cancels the GUI.
%   EEG - the input dataset, or in GUI mode the one loaded in the window
%
%   General:
%     p.measure       'RCMFE' | 'SampEn' | 'FuzzEn' | 'ExSEnt' | 'FracDim' |
%                     'HigFracDim' | 'EnvDFA' | 'Irreversibility' | 'Attractor' | 'Aperiodic' | 'MSE' | 'mMSE' |
%                     'MFE' | 'RCMFE' | 'RCmvMFE'             (default: 'RCMFE')
%     p.domain        'channel' (scalp channels) | 'ica'     (default: 'channel')
%                     'ica' runs the measure on EEG.icaact; the channel
%                     selection is ignored and all ICs are used.
%     p.chanlist       cell array of channel labels           (default: all)
%     p.tau            time lag for embedding                 (default: 1)
%     p.m              embedding dimension                    (default: 2)
%     p.r              similarity bound (fraction of SD)      (default: 0.15)
%     p.vis            plot outputs                           (default: true)
%     p.parallel       use parallel computing                 (default: true)
%     p.progress       print progress to console              (default: true)
%
%   Multiscale (MSE, mMSE, MFE, RCMFE, RCmvMFE):
%     p.coarsing         coarse-graining: 'mean'|'median'|'std'|'var'   (default: 'mean')
%     p.num_scales       number of scale factors                        (default: 30)
%     p.timescales       time scales in seconds, in place of num_scales (default: [])
%                        rounded to whole samples in ascent_compute
%     p.zNorm            varying-tolerance rescaling, integer 0-4       (default: 0 = OFF)
%                        Ignored by mMSE and RCmvMFE (not supported).
%     p.filter_mode      'lowpass' | 'narrowband' | 'none' (mMSE only)  (default: 'lowpass' if mMSE)
%     p.FilterType       'fir' | 'butter' (mMSE low-pass only)         (default: 'fir')
%     p.StartPoints      'pooled' | 'average' (mMSE filt-skip)        (default: 'pooled')
%     p.scaleFreq        label scales with frequencies in the plots    (default: on for mMSE
%                        low-pass/band-pass, off otherwise; approximate for mean/median
%                        coarse-graining, unavailable for SD/variance)
%     p.TimeWin          window length for time-resolved mMSE          (default: [])
%     p.TimeStep         step size for time-resolved mMSE              (default: [])
%     p.TimeOnly         compute only time-resolved mMSE               (default: false)
%
%   Fuzzy (FuzzEn, MFE, RCMFE, RCmvMFE):
%     p.n              fuzzy power                            (default: 2)
%     p.kernel_meth    kernel type: 'exponential'|...         (default: 'exponential')
%     p.blocksize      block size for fuzzy computation       (default: 256)
%     p.fuzzy_mode     'local' | ...                          (default: 'local')
%
%   HigFracDim:
%     p.kmax           largest Higuchi interval in samples   (default: 16)
%
%   EnvDFA, Irreversibility, Attractor:
%     p.dfaBands       [bands x 2] Hz                         (default: [4 8; 8 13; 13 30])
%     p.dfaFitRange    [min max] window length fitted, s      (default: [] = per band)
%     p.irrevLags      lags in ms                             (default: [4 20 40])
%     p.attractorDelays delays in ms                          (default: [4 25])
%
%   Sampling rate:
%     p.timebase       rate (Hz) at which tau, Higuchi intervals and scales are
%                      counted, in place of samples           (default: [])
%
%   Aperiodic:
%     p.freqRange      PSD frequency range [fMin fMax] Hz     (default: [1 40])
%     p.winSec         Welch segment length (s)               (default: 4)
%     p.psdOverlap     Welch segment overlap fraction         (default: 0.5)
%     p.windowType     taper window type                      (default: 'hann')
%     p.aperiodicMode  'fixed' | 'knee'                       (default: 'fixed')
%     p.fitFreqRange   specparam fitting range [fMin fMax] Hz (default: p.freqRange)
%     p.maxPeaks       max number of spectral peaks to fit    (default: 3)
%     p.minPeakHeight  min peak height above aperiodic (log)  (default: 0.05)
%     p.peakThreshold  peak detection threshold (SDs)         (default: 2.0)
%     p.peakWidthLimits [min max] peak width in Hz            (default: [1 12])
%     p.correctAperiodic save the PSD divided by the aperiodic background
%                      (corrected PSD, ratio: lambda = 1)     (default: true)
%     p.alphaBand      [fMin fMax] Hz for saved alpha power   (default: [8 13])
%     p.apBackground   background under the alpha power and the corrected PSD:
%                      'specparam' | 'censored'               (default: 'specparam')
%     p.bgFitRange     censored fit range [fMin fMax] Hz      (default: [2 45])
%     p.bgCensor       window(s) left out of it, one row each (default: [6 16])
%     p.timeResolved   sliding-window aperiodic fit           (default: false)
%
%   Spectral covariates (every measure except Aperiodic):
%     p.spectralCovariates  save aperiodic exponent/offset and alpha power of the same
%                           signals next to the entropy (default: true), using the
%                           aperiodic settings above
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

% ----------------------------
% Initialize all fields to []
% ----------------------------
p.measure          = [];
p.domain           = [];
p.chanlist         = [];
p.tau              = [];
p.m                = [];
p.r                = [];
p.vis              = [];
p.parallel         = [];
p.progress         = [];

% Multiscale
p.coarsing         = [];
p.num_scales       = [];
p.timescales       = [];
p.kmax             = [];
p.dfaBands         = [];
p.dfaFitRange      = [];
p.irrevLags        = [];
p.attractorDelays  = [];
p.timebase         = [];
p.IncludeScale1    = [];
p.zNorm            = [];
p.filter_mode      = [];
p.FilterType       = [];
p.StartPoints      = [];
p.scaleFreq        = [];
p.TimeWin          = [];
p.TimeStep         = [];
p.TimeOnly         = [];

% Fuzzy
p.n                = [];
p.kernel_meth      = [];
p.blocksize        = [];
p.fuzzy_mode       = [];

% Aperiodic
p.freqRange        = [];
p.winSec           = [];
p.psdOverlap       = [];
p.windowType       = [];
p.aperiodicMode    = [];
p.fitFreqRange     = [];
p.maxPeaks         = [];
p.minPeakHeight    = [];
p.peakThreshold    = [];
p.peakWidthLimits  = [];
p.correctAperiodic = [];
p.alphaBand        = [];
p.apBackground     = [];
p.bgFitRange       = [];
p.bgCensor         = [];
p.timeResolved     = [];
p.slidWinSec       = [];
p.slidOverlap      = [];
p.slidNAvg         = [];
p.slidPeakWidthLimits = [];
p.spectralCovariates = [];
p.surrogates        = [];
p.surrogateMethod   = [];
p.surrogateSeed     = [];
p.surrogateMatchEnds = [];
p.save               = [];

% ----------------------------
% GUI or name-value parsing
% ----------------------------
if isempty(varargin) || (numel(varargin) == 1 && isempty(varargin{1}))

    % --- GUI mode ---
    [p.measure, p.chanlist, p.tau, p.m, p.coarsing, p.num_scales, extraParams, ...
     p.n, p.vis, p.parallel, p.progress, p.domain, EEG] = ascent_compute_gui(EEG);   % EEG: may be loaded in the GUI

    if isempty(p.measure)
        p = [];     % signal abort to caller
        return
    end

    % Settings of EnvDFA and Irreversibility
    if isstruct(extraParams) && isfield(extraParams, 'dfaBands'),  p.dfaBands  = extraParams.dfaBands;  end
    if isstruct(extraParams) && isfield(extraParams, 'irrevLags'), p.irrevLags = extraParams.irrevLags; end
    if isstruct(extraParams) && isfield(extraParams, 'attractorDelays'), p.attractorDelays = extraParams.attractorDelays; end

    % Unpack aperiodic GUI struct
    if strcmpi(p.measure, 'Aperiodic') && isstruct(extraParams)
        p.freqRange        = extraParams.freqRange;
        p.winSec           = extraParams.winSec;
        p.psdOverlap       = extraParams.overlap;
        p.windowType       = extraParams.window;
        p.aperiodicMode    = extraParams.aperiodicMode;
        p.fitFreqRange     = extraParams.fitFreqRange;
        p.maxPeaks         = extraParams.maxPeaks;
        p.minPeakHeight    = extraParams.minPeakHeight;
        p.peakThreshold    = extraParams.peakThreshold;
        p.peakWidthLimits  = extraParams.peakWidthLimits;
        p.correctAperiodic = extraParams.correctAperiodic;
        if isfield(extraParams, 'apBackground')
            p.apBackground = extraParams.apBackground;
            p.bgFitRange   = extraParams.bgFitRange;
            p.bgCensor     = extraParams.bgCensor;
        end
        p.timeResolved     = extraParams.timeResolved;
        p.slidWinSec       = extraParams.slidWinSec;
        p.slidOverlap      = extraParams.slidOverlap;
        p.slidNAvg         = extraParams.slidNAvg;
        p.slidPeakWidthLimits = extraParams.slidPeakWidthLimits;
    end

else

    % --- Name-value mode ---
    if mod(numel(varargin), 2) ~= 0
        error('Options must be provided as name-value pairs.');
    end
    for k = 1:2:numel(varargin)
        key = lower(string(varargin{k}));
        val = varargin{k+1};
        switch key
            case 'measure',          p.measure          = val;
            case 'domain'
                dm = lower(char(val));
                switch dm
                    case {'channel','channels','chan','scalp'}, p.domain = 'channel';
                    case {'ica','ic','comp','components'},      p.domain = 'ica';
                    otherwise
                        error('domain must be ''channel'' or ''ica'' (got ''%s'').', dm);
                end
            case 'chanlist'
                if ischar(val) || isstring(val)
                    if strcmpi(string(val), 'all')
                        p.chanlist = {EEG.chanlocs.labels}';
                    else
                        p.chanlist = regexp(char(val), '[^,\s]+', 'match')';
                    end
                elseif iscell(val),  p.chanlist         = val(:);
                else, error('chanlist must be ''all'', a string, or a cellstr.');
                end
            case 'tau',              p.tau              = double(val);
            case 'm',                p.m                = double(val);
            case 'r',                p.r                = double(val);
            case 'vis',              p.vis              = logical(val);
            case 'parallel',         p.parallel         = logical(val);
            case 'progress',         p.progress         = logical(val);
            case 'coarsing',         p.coarsing         = val;
            case 'num_scales',       p.num_scales       = double(val);
            case 'timescales'
                if ~isnumeric(val), error('timescales must be numeric (seconds).'); end
                p.timescales = double(val);
            case 'kmax',             p.kmax             = double(val);
            case 'timebase',         p.timebase         = double(val);
            case 'dfabands',         p.dfaBands         = double(val);
            case 'dfafitrange',      p.dfaFitRange      = double(val);
            case 'irrevlags',        p.irrevLags        = double(val);
            case 'attractordelays',  p.attractorDelays  = double(val);
            case 'includescale1',    p.IncludeScale1    = logical(val);
            case 'znorm',            p.zNorm            = double(val);
            case 'filter_mode',      p.filter_mode      = val;
            case 'filtertype',       p.FilterType       = val;
            case 'startpoints',      p.StartPoints      = val;
            case 'scalefreq',        p.scaleFreq        = logical(val);
            case 'spectralcovariates', p.spectralCovariates = logical(val);
            case 'surrogates',       p.surrogates       = double(val);
            case 'surrogatemethod',  p.surrogateMethod  = lower(char(val));
            case 'surrogateseed',    p.surrogateSeed    = double(val);
            case 'surrogatematchends', p.surrogateMatchEnds = logical(val);
            case 'timewin',          p.TimeWin          = double(val);
            case 'timestep',         p.TimeStep         = double(val);
            case 'timeonly',         p.TimeOnly         = logical(val);
            case 'n',                p.n                = double(val);
            case 'kernel',           p.kernel_meth      = val;
            case 'fuzzy_mode',       p.fuzzy_mode       = val;
            case 'blocksize',        p.blocksize        = double(val);
            case 'freqrange',        p.freqRange        = double(val);
            case 'winsec',           p.winSec           = double(val);
            case 'overlap',          p.psdOverlap       = double(val);
            case 'window',           p.windowType       = val;
            case 'aperiodicmode',    p.aperiodicMode    = val;
            case 'fitfreqrange',     p.fitFreqRange     = double(val);
            case 'maxpeaks',         p.maxPeaks         = double(val);
            case 'minpeakheight',    p.minPeakHeight    = double(val);
            case 'peakthreshold',    p.peakThreshold    = double(val);
            case 'peakwidthlimits',  p.peakWidthLimits  = double(val);
            case 'correctaperiodic', p.correctAperiodic = logical(val);
            case 'alphaband',        p.alphaBand        = double(val);
            case 'apbackground',     p.apBackground     = lower(char(val));
            case 'bgfitrange',       p.bgFitRange       = double(val);
            case 'bgcensor',         p.bgCensor         = double(val);
            case 'timeresolved',     p.timeResolved     = logical(val);
            case 'slidwinsec',       p.slidWinSec       = double(val);
            case 'slidoverlap',      p.slidOverlap      = double(val);
            case 'slidnavg',         p.slidNAvg         = double(val);
            case 'slidpeakwidthlimits', p.slidPeakWidthLimits = double(val);
            case 'save'
                % Batch-mode save policy consumed here ('never'|'auto'|'always');
                % ascent_compute acts on it after computing. Not a GUI parameter.
                p.save = val;
            otherwise
                error('Unknown option: %s', key);
        end
    end
end

% ----------------------------
% Apply defaults
% ----------------------------

if isempty(p.domain)
    p.domain = 'channel';
end
if isempty(p.chanlist)
    if strcmpi(p.domain,'channel')
        disp('No channels selected: using all channels (default).');
    end
    p.chanlist = {EEG.chanlocs.labels}';
end
if isempty(p.measure)
    disp('No measure selected: using RCMFE (default).');
    p.measure = 'RCMFE';
end
if isempty(p.tau)
    disp('No time lag selected: using tau = 1 (default).');
    p.tau = 1;
end
% mvFuzzEn also takes one value per channel
perChan = strcmpi(p.measure, 'mvFuzzEn');
if isempty(p.tau) || (~isscalar(p.tau) && ~perChan) || ~all(isfinite(p.tau(:))) || any(p.tau(:) < 1) || any(p.tau(:) ~= round(p.tau(:)))
    error('tau must be a whole number of samples (1, 2, ...); see ''timebase'' to count it in time.');
end
if ~isempty(p.timebase) && ~(isscalar(p.timebase) && isfinite(p.timebase) && p.timebase > 0)
    error('timebase must be a sampling rate in Hz, e.g. 256.');
end
if isempty(p.m)
    disp('No embedding dimension selected: using m = 2 (default).');
    p.m = 2;
end
if isempty(p.m) || (~isscalar(p.m) && ~perChan) || ~all(isfinite(p.m(:))) || any(p.m(:) < 1) || any(p.m(:) ~= round(p.m(:)))
    error('m (embedding dimension) must be a positive whole number.');
end
if isempty(p.r)
    disp('No similarity bound selected: using r = 0.15 (default).');
    p.r = 0.15;
end
if isempty(p.vis),       p.vis       = true;  end
if isempty(p.progress)
    disp('Progress tracking not set: ON (default).');
    p.progress = true;
end
if isempty(p.parallel)
    disp('Parallel computing not set: ON (default).');
    p.parallel = true;
end
% Always numeric: ascent_compute unpacks p.zNorm for every measure, not just
% the multiscale ones that actually use it.
if isempty(p.zNorm)
    p.zNorm = 0;    % fixed tolerance across scales (classic Costa)
end
if ~isscalar(p.zNorm) || ~ismember(p.zNorm, 0:4)
    error(['zNorm must be an integer 0-4 (0 = fixed tolerance across scales, ' ...
           '1 = std, 2 = var, 3 = mad(mean), 4 = mad(median)).']);
end

% Multiscale defaults
if contains(lower(p.measure), {'mse','mmse','mfe','cmfe','rcmfe','rcmvmfe'})
    if isempty(p.coarsing)
        disp('No coarse-graining method selected: using Mean (default).');
        p.coarsing = 'mean';
    end
    if isempty(p.num_scales)
        disp('Number of scales not set: using 30 (default).');
        p.num_scales = 30;
    end
    if isempty(p.IncludeScale1)
        p.IncludeScale1 = false;   % multiscale measures skip scale 1 by default
    end
    if ~isempty(p.timescales) && ~(isvector(p.timescales) && all(isfinite(p.timescales) & p.timescales > 0))
        error('timescales must be a vector of positive durations in seconds.');
    end
    % mMSE and RCmvMFE have no varying-tolerance option; say so rather than
    % silently dropping the request.
    if p.zNorm ~= 0 && any(strcmpi(p.measure, {'mMSE','RCmvMFE'}))
        warning('zNorm is not supported by %s: using a fixed tolerance across scales (zNorm = 0).', p.measure);
        p.zNorm = 0;
    end
    if isempty(p.filter_mode)
        if strcmpi(p.measure, 'mmse')
            p.filter_mode = 'lowpass';
            disp('Scale filtering: low-pass filt-skip (Kosciessa et al. 2020).');
        else
            p.filter_mode = 'none';
        end
    end
    if isempty(p.FilterType),  p.FilterType  = 'fir';    end
    if isempty(p.StartPoints), p.StartPoints = 'pooled'; end
    if isempty(p.scaleFreq)
        % On where each scale's frequency range is set by a filter
        p.scaleFreq = strcmpi(p.measure, 'mmse') && ~strcmpi(p.filter_mode, 'none');
    end
    if isempty(p.TimeWin),  p.TimeWin  = []; end
    if isempty(p.TimeStep), p.TimeStep = []; end
    if isempty(p.TimeOnly), p.TimeOnly = false; end
end

% Fuzzy defaults
if contains(lower(p.measure), {'fuzzen','mfe','cmfe','rcmfe','rcmvmfe'})
    if isempty(p.n)
        disp('No fuzzy power selected: using n = 2 (default).');
        p.n = 2;
    end
    if isempty(p.kernel_meth)
        disp('Kernel method not set: using exponential (default).');
        p.kernel_meth = 'exponential';
    end
    if isempty(p.blocksize)
        disp('BlockSize not set: using 256 (default).');
        p.blocksize = 256;
    end
    if isempty(p.fuzzy_mode)
        disp('Fuzzy mode not set: using local (default).');
        p.fuzzy_mode = 'local';
    end
    % Say so rather than silently ignoring the request
    if ~strcmpi(p.kernel_meth, 'exponential') && any(strcmpi(p.measure, {'CMFE','RCMFE','RCmvMFE'}))
        warning('%s has the exponential kernel only.', p.measure);
        p.kernel_meth = 'exponential';
    end
    if ~strcmpi(p.fuzzy_mode, 'local') && ~any(strcmpi(p.measure, {'FuzzEn','MFE','CMFE'}))
        warning('fuzzy_mode applies to FuzzEn, MFE and CMFE only.');
        p.fuzzy_mode = 'local';
    end
end

% Higuchi fractal dimension
if strcmpi(p.measure, 'HigFracDim')
    if isempty(p.kmax), p.kmax = 16; end
    if ~isscalar(p.kmax) || ~isfinite(p.kmax) || p.kmax < 4 || p.kmax ~= round(p.kmax)
        error('kmax must be a whole number of at least 4 (the fit needs 4 intervals).');
    end
elseif ~isempty(p.kmax)
    warning('kmax applies to HigFracDim only; ignored for %s.', p.measure);
end

% Envelope DFA and time irreversibility
if strcmpi(p.measure, 'EnvDFA')
    if isempty(p.dfaBands), p.dfaBands = [4 8; 8 13; 13 30]; end
    if size(p.dfaBands,2) ~= 2 || ~all(isfinite(p.dfaBands(:))) || any(p.dfaBands(:,1) <= 0) || any(diff(p.dfaBands,1,2) <= 0)
        error('dfabands must have one [low high] row in Hz per band, e.g. [4 8; 8 13].');
    end
    if ~isempty(p.dfaFitRange) && ~(numel(p.dfaFitRange) == 2 && p.dfaFitRange(1) > 0 && diff(p.dfaFitRange(:)) > 0)
        error('dfafitrange must be [min max] in seconds, e.g. [2 20].');
    end
elseif strcmpi(p.measure, 'Irreversibility')
    if isempty(p.irrevLags), p.irrevLags = [4 20 40]; end
    if ~isvector(p.irrevLags) || ~all(isfinite(p.irrevLags) & p.irrevLags > 0)
        error('irrevlags must be one or more positive lags in ms, e.g. [4 20 40].');
    end
elseif strcmpi(p.measure, 'Attractor')
    if isempty(p.attractorDelays), p.attractorDelays = [4 25]; end
    if ~isvector(p.attractorDelays) || ~all(isfinite(p.attractorDelays) & p.attractorDelays > 0)
        error('attractordelays must be one or more positive delays in ms, e.g. [4 25].');
    end
    p.attractorDelays = p.attractorDelays(:).';
end

% ExSEnt segments the signal at its extrema and has no time lag
if strcmpi(p.measure, 'ExSEnt') && p.tau ~= 1
    warning('ExSEnt has no time lag: tau = %g is not used.', p.tau);
    p.tau = 1;
end

% Surrogate test
if isempty(p.surrogates),      p.surrogates      = 0;       end
if isempty(p.surrogateMethod), p.surrogateMethod = 'gaussphase'; end
if isempty(p.surrogateMatchEnds), p.surrogateMatchEnds = true; end
if isempty(p.surrogateSeed),   p.surrogateSeed   = 1;       end
if ~isscalar(p.surrogates) || p.surrogates < 0 || p.surrogates ~= round(p.surrogates)
    error('surrogates must be 0 (off) or a positive integer.');
end
if ~any(strcmp(p.surrogateMethod, {'gaussphase','phase','iaaft'}))
    error('surrogatemethod must be ''gaussphase'', ''phase'' or ''iaaft''.');
end
if p.surrogates > 0 && strcmpi(p.measure, 'aperiodic')
    warning('No surrogate test for Aperiodic: surrogates keep the spectrum by construction.');
    p.surrogates = 0;
end
if p.surrogates > 0 && strcmp(p.surrogateMethod, 'iaaft') && any(strcmpi(p.measure, {'mvFuzzEn','RCmvMFE'}))
    warning(['IAAFT surrogates do not keep the correlations between channels, which %s ' ...
        'depends on: use ''surrogatemethod'', ''phase'' to test nonlinearity alone.'], p.measure);
end

% Spectral covariates: saved next to every measure except Aperiodic itself
if isempty(p.spectralCovariates)
    p.spectralCovariates = ~strcmpi(p.measure, 'aperiodic');
end

% Aperiodic defaults (also used for the spectral covariates)
if strcmpi(p.measure, 'aperiodic') || p.spectralCovariates
    if isempty(p.freqRange),        p.freqRange        = [1 40];       end
    if isempty(p.winSec),           p.winSec           = 4;            end
    if isempty(p.psdOverlap),       p.psdOverlap       = 0.5;          end
    if isempty(p.windowType),       p.windowType       = 'hann';       end
    if isempty(p.aperiodicMode),    p.aperiodicMode    = 'fixed';      end
    if isempty(p.fitFreqRange),     p.fitFreqRange     = p.freqRange;  end
    if isempty(p.maxPeaks),         p.maxPeaks         = 3;            end
    if isempty(p.minPeakHeight),    p.minPeakHeight    = 0.05;         end
    if isempty(p.peakThreshold),    p.peakThreshold    = 2.0;          end
    if isempty(p.peakWidthLimits),  p.peakWidthLimits  = [1 12];       end
    if isempty(p.correctAperiodic), p.correctAperiodic = true;         end
    if isempty(p.alphaBand),        p.alphaBand        = [8 13];       end
    if isempty(p.apBackground),     p.apBackground     = 'specparam';  end
    if isempty(p.bgFitRange),       p.bgFitRange       = [2 45];       end
    if isempty(p.bgCensor) && ~isequal(size(p.bgCensor), [0 2]), p.bgCensor = [6 16]; end
    if ~any(strcmpi(p.apBackground, {'specparam', 'censored'}))
        error('''apbackground'' must be ''specparam'' or ''censored''.');
    end
    if numel(p.bgFitRange) ~= 2 || p.bgFitRange(1) >= p.bgFitRange(2) || p.bgFitRange(1) <= 0
        error('''bgfitrange'' must be [fMin fMax] Hz with 0 < fMin < fMax.');
    end
    if ~isempty(p.bgCensor) && (size(p.bgCensor, 2) ~= 2 || any(p.bgCensor(:,1) >= p.bgCensor(:,2)))
        error('''bgcensor'' must be [lo hi] Hz, one row per window.');
    end
    if strcmpi(p.apBackground, 'censored') && ...
            (p.alphaBand(1) < p.bgFitRange(1) || p.alphaBand(2) > p.bgFitRange(2))
        warning('The alpha band [%g %g] Hz lies outside the censored fit range [%g %g] Hz.', ...
            p.alphaBand, p.bgFitRange);
    end
    if isempty(p.timeResolved),     p.timeResolved     = false;        end
    if isempty(p.slidWinSec),       p.slidWinSec       = 2;            end
    if isempty(p.slidOverlap),      p.slidOverlap      = 0.5;          end
    if isempty(p.slidNAvg),         p.slidNAvg         = 5;            end
    if isempty(p.slidPeakWidthLimits), p.slidPeakWidthLimits = [2 8]; end

end