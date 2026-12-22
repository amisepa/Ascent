function [psd, freqs] = compute_psd(data, fs, varargin)
% compute_psd - Compute Welch PSD (linear) for use with specparam/FOOOF.
%
% INPUTS:
%   data        - [channels x samples] or [1 x samples]
%   fs          - sampling rate (Hz)
%
% OPTIONAL NAME-VALUE:
%   'freqRange'  - [fMin fMax] Hz to retain (default: [1 40])
%   'winSec'     - segment length in seconds (default: 4; gives 0.25 Hz resolution)
%   'overlap'    - fractional overlap 0-1 (default: 0.5)
%   'window'     - window type string accepted by window() (default: 'hann')
%   'nfft'       - DFT points; [] = next power of 2 >= seg length (default: [])
%   'detrend'    - linear detrend entire signal before Welch (default: true)
%   'Progress'   - print per-channel progress to console (default: true)
%   'Parallel'   - use parfor across channels (default: true)
%   'Breaks'     - first sample of each new segment (epochs, boundaries; default:
%                  none). Each segment is detrended on its own and the Welch
%                  windows stay within a segment: the PSD averages every window
%                  that fits in a segment. Segments shorter than winSec are left out.
%
% OUTPUTS:
%   psd         - [channels x freqs] linear power spectral density (uV^2/Hz)
%   freqs       - [1 x freqs] frequency vector (Hz)
%
% NOTES:
%   - Returns one-sided linear PSD, ready for specparam/FOOOF (no dB conversion).
%   - winSec >= 2 s is recommended so that freq resolution <= 0.5 Hz, satisfying
%     specparam's requirement that peak_width_limits(1) >= 2 * freq_resolution
%     (Donoghue et al. 2020, Nature Neuroscience).
%
% USAGE:
%   [psd, freqs] = compute_psd(EEG.data, EEG.srate, 'freqRange', [1 40], ...
%       'winSec', 4, 'overlap', 0.5, 'window', 'hann', 'nfft', [], 'detrend', true);
%
% References:
%   Donoghue, T., Haller, M., Peterson, E. J., et al. (2020). Parameterizing neural
%     power spectra into periodic and aperiodic components. Nat Neurosci, 23,
%     1655-1665.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

% --- parse inputs ---
p = inputParser;
addRequired(p,  'data');
addRequired(p,  'fs',         @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'freqRange',  [1 40],    @(x) isnumeric(x) && numel(x)==2);
addParameter(p, 'winSec',     4,         @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'overlap',    0.5,       @(x) isnumeric(x) && x >= 0 && x < 1);
addParameter(p, 'window',     'hann',    @ischar);
addParameter(p, 'nfft',       [],        @(x) isempty(x) || (isnumeric(x) && isscalar(x)));
addParameter(p, 'detrend',    true,      @islogical);
addParameter(p, 'Progress',   true,     @islogical);
addParameter(p, 'Parallel',   true,     @islogical);
addParameter(p, 'Breaks',     [],       @(x) isnumeric(x) && (isempty(x) || isvector(x)));
parse(p, data, fs, varargin{:});
opt = p.Results;

% --- build window vector ---
segLen   = round(opt.winSec * fs);              % samples per segment
noverlap = round(opt.overlap * segLen);          % overlap in samples
win      = window(str2func(opt.window), segLen); % e.g. hann(segLen)

% --- nfft: zero-pad to next power of 2 for smoother curve ---
if isempty(opt.nfft)
    nfft = 2^nextpow2(segLen);
else
    nfft = opt.nfft;
end

% validate: nfft must be >= segLen
if nfft < segLen
    warning('nfft (%d) < segLen (%d); setting nfft = segLen.', nfft, segLen);
    nfft = segLen;
end

% --- warn if freq resolution is too coarse for specparam ---
freqRes = fs / segLen;
if freqRes > 0.5
    warning(['Frequency resolution is %.3f Hz (winSec = %.1f s). ' ...
             'specparam recommends freq_res <= 0.5 Hz (winSec >= 2 s) ' ...
             'to avoid overfitting noise as peaks.'], freqRes, opt.winSec);
end

if opt.Progress
    fprintf(['PSD settings: window = %s, segLen = %d samples (%.2f s), ' ...
             'overlap = %.0f%%, nfft = %d, freq_res = %.4f Hz\n'], ...
            opt.window, segLen, segLen/fs, opt.overlap*100, nfft, freqRes);
end

% --- optionally linear-detrend entire signal before Welch ---
[segF, segL] = segment_limits(size(data, 2), opt.Breaks);
if numel(segF) > 1
    % Segments: detrend each, and average the Welch windows that fit in them
    useSeg = segL - segF + 1 >= segLen;
    if ~any(useSeg)
        error('compute_psd:ShortSegments', ['No segment is as long as the %.3g-s Welch window ' ...
            '(longest %.3g s): use a shorter window (winSec).'], opt.winSec, max(segL - segF + 1) / fs);
    end
    segF = segF(useSeg); segL = segL(useSeg);
    nWin = floor((segL - segF + 1 - noverlap) / (segLen - noverlap));   % Welch windows per segment
    [~, freqs_full] = pwelch(zeros(segLen, 1), win, noverlap, nfft, fs);
    fMask = freqs_full >= opt.freqRange(1) & freqs_full <= opt.freqRange(2);
    freqs = freqs_full(fMask)';
    psd   = zeros(size(data, 1), sum(fMask));
    for k = 1:numel(segF)
        X = double(data(:, segF(k):segL(k)))';
        if opt.detrend, X = detrend(X, 'linear'); end   % down the columns: each channel over time
        pxx = pwelch(X, win, noverlap, nfft, fs);       % one column per channel
        psd = psd + nWin(k) * pxx(fMask, :)';
    end
    psd = psd / sum(nWin);
    if opt.Progress
        fprintf('PSD: %d of %d segments long enough, %d Welch windows.\n', numel(segF), numel(useSeg), sum(nWin));
    end
    return
end

if opt.detrend
    % detrend works down columns, and data is [channels x samples]: transpose so
    % each channel is detrended over time (detrend(data) removes a trend across
    % channels at every sample instead)
    data = detrend(data', 'linear')';
end

% --- compute Welch PSD per channel ---
nChan = size(data, 1);

% first call to get frequency vector
[pxx_tmp, freqs_full] = pwelch(data(1,:)', win, noverlap, nfft, fs);

% frequency mask
fMask = freqs_full >= opt.freqRange(1) & freqs_full <= opt.freqRange(2);
freqs = freqs_full(fMask)';
psd   = nan(nChan, sum(fMask));

if opt.Parallel && has_parallel()

    % parfor: progress tracking via per-channel fprintf (no in-place overwrite,
    % parfor workers write asynchronously so order is not guaranteed)
    showProgress = opt.Progress;   % not opt inside parfor: it would send the data to every worker
    if showProgress
        fprintf('Computing PSD in parallel (%d channels)...\n', nChan);
    end
    parfor iChan = 1:nChan
        pxx = pwelch(data(iChan,:)', win, noverlap, nfft, fs);  %#ok<PFBNS>
        psd(iChan,:) = pxx(fMask)';                             %#ok<PFBNS>
        if showProgress
            fprintf('  channel %d/%d done\n', iChan, nChan);
        end
    end
    if opt.Progress, fprintf('PSD done.\n'); end

else

    if opt.Progress, fprintf('Computing PSD (%d channels)...\n', nChan); end
    for iChan = 1:nChan
        pxx = pwelch(data(iChan,:)', win, noverlap, nfft, fs);
        psd(iChan,:) = pxx(fMask)';
    end

end