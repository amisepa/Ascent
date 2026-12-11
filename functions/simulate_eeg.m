function [X, info] = simulate_eeg(type, fs, dur, varargin)
% simulate_eeg  Synthetic EEG-like signals for testing the measures.
%
%   [X, info] = simulate_eeg(type, fs, dur, 'N', 8, 'Seed', 1, ...)
%
%   Each signal is made at 'BaseRate' (2048 Hz) and resampled to fs with an
%   anti-aliasing filter, as an amplifier records a continuous signal. With a
%   vector fs, X is a cell array holding the same signals at each rate.
%
%   type : 'white'     white Gaussian noise, made at each rate itself (flat up
%                      to its Nyquist frequency; not the same signal across rates)
%          'aperiodic' Gaussian 1/f^Exponent noise (random amplitudes and phases)
%          'alpha'     'aperiodic' plus an alpha peak: log10 power raised by
%                      PeakHeight at PeakFreq, Gaussian in frequency with SD
%                      PeakWidth (specparam's model)
%          'rossler'   x of the Rossler system (a = b = .2, c = 5.7, chaotic),
%                      time-scaled so that its main rhythm is at PeakFreq, plus
%                      'aperiodic' noise with NoiseRatio times its SD
%   fs   : sampling rate(s), Hz
%   dur  : duration, s
%
%   Options:
%     'N'          number of signals (rows of X)                   (default 1)
%     'Seed'       random seed: the same seed gives the same signals (default 1)
%     'Exponent'   aperiodic exponent                              (default 1.5)
%     'FlatBelow'  aperiodic spectrum flat below this frequency, Hz (default 0.5)
%     'PeakFreq'   alpha (or Rossler) frequency, Hz                (default 10)
%     'PeakHeight' alpha peak above the aperiodic, log10 power      (default 1)
%     'PeakWidth'  alpha peak SD, Hz                               (default 1)
%     'NoiseRatio' Rossler: SD of the added noise / SD of x         (default .5)
%     'Floor'      white noise floor equal to the aperiodic power at this
%                  frequency, Hz; Inf for none                     (default Inf)
%     'Lowpass'    zero-phase FIR low-pass, passband edge in Hz, before
%                  resampling, as in preprocessing; [] for none     (default [])
%     'Highpass'   zero-phase FIR high-pass, passband edge in Hz; [] for none
%                  (default [])
%                  Both filters follow EEGLAB's pop_eegfiltnew defaults:
%                  windowed sinc (Hamming), transition band 25% of the edge
%                  (at least 2 Hz, at most the edge for a high-pass), -6 dB
%                  at the middle of the transition, zero phase (the magnitude
%                  of one pass, as pop_eegfiltnew's delay-compensated filter)
%     'AntiAlias'  acquisition low-pass at this fraction of each output rate,
%                  passband edge, applied before resampling to that rate, as an
%                  amplifier does (e.g. .2); [] for resample's filter only
%                  (default [])
%     'BaseRate'   rate the signals are made at, Hz                (default 2048)
%
%   Signals have unit SD at the base rate (after 'Highpass' and 'Lowpass', before
%   'AntiAlias').
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

p = inputParser;
p.addRequired('type', @(s) any(strcmpi(s, {'white','aperiodic','alpha','rossler'})));
p.addRequired('fs',  @(x) isnumeric(x) && all(x > 0));
p.addRequired('dur', @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('N', 1,            @(x) isscalar(x) && x >= 1 && x == round(x));
p.addParameter('Seed', 1,         @(x) isscalar(x));
p.addParameter('Exponent', 1.5,   @(x) isscalar(x));
p.addParameter('FlatBelow', .5,   @(x) isscalar(x) && x > 0);
p.addParameter('PeakFreq', 10,    @(x) isscalar(x) && x > 0);
p.addParameter('PeakHeight', 1,   @(x) isscalar(x));
p.addParameter('PeakWidth', 1,    @(x) isscalar(x) && x > 0);
p.addParameter('NoiseRatio', .5,  @(x) isscalar(x) && x >= 0);
p.addParameter('Floor', Inf,      @(x) isscalar(x) && x > 0);
p.addParameter('Lowpass', [],     @(x) isempty(x) || (isscalar(x) && x > 0));
p.addParameter('Highpass', [],    @(x) isempty(x) || (isscalar(x) && x > 0));
p.addParameter('AntiAlias', [],   @(x) isempty(x) || (isscalar(x) && x > 0 && x < .5));
p.addParameter('BaseRate', 2048,  @(x) isscalar(x) && x > 0);
p.parse(type, fs, dur, varargin{:});
o = p.Results;
type = lower(type);
fb = o.BaseRate;
if any(fs > fb), error('simulate_eeg: fs cannot exceed BaseRate (%g Hz).', fb); end
if ~isempty(o.Lowpass) && o.Lowpass >= min(fs) / 2
    warning('simulate_eeg: Lowpass %g Hz is at or above the Nyquist frequency of %g Hz.', o.Lowpass, min(fs));
end
rs = RandStream('mt19937ar', 'Seed', o.Seed);
info = o; info.type = type;

if strcmp(type, 'white')
    X = cell(1, numel(fs));
    for k = 1:numel(fs)
        X{k} = randn(rs, o.N, round(dur * fs(k)));
    end
    if isscalar(fs), X = X{1}; end
    return
end

% Signals as columns at the base rate, with padding at each end so that the
% filter and resampling transients fall outside the part kept (the 1-Hz
% high-pass is 6.6 s long at 2048 Hz: half of it is 3.3 s)
pad = 4;
nb  = round((dur + 2*pad) * fb);
switch type
    case {'aperiodic', 'alpha'}
        Y = colored_noise(nb, fb, o, strcmp(type, 'alpha'), rs);
    case 'rossler'
        Y = rossler_x(nb, fb, o.N, o.PeakFreq, rs);
        Y = Y ./ std(Y, 0, 1);
        if o.NoiseRatio > 0
            Z = colored_noise(nb, fb, o, false, rs);
            Y = Y + o.NoiseRatio * Z ./ std(Z, 0, 1);
        end
end
if ~isempty(o.Highpass)
    Y = fir_zero_phase(Y, fb, o.Highpass, 'high');
end
if ~isempty(o.Lowpass)
    Y = fir_zero_phase(Y, fb, o.Lowpass, 'low');
end
Y = Y ./ std(Y, 0, 1);

X = cell(1, numel(fs));
for k = 1:numel(fs)
    [up, dn] = rat(fs(k) / fb);
    Yk = Y;
    if ~isempty(o.AntiAlias)
        Yk = fir_zero_phase(Yk, fb, o.AntiAlias * fs(k), 'low');
    end
    Yk = resample(Yk, up, dn);                   % anti-aliasing FIR (Kaiser)
    keep = round(pad * fs(k)) + (1:round(dur * fs(k)));
    X{k} = Yk(keep, :).';
end
if isscalar(fs), X = X{1}; end
end


function Y = colored_noise(nb, fb, o, withPeak, rs)
% Gaussian noise with the requested power spectrum, as columns [nb x N]
nh = floor(nb/2) + 1;
f  = (0:nh-1).' * fb / nb;
P  = max(f, o.FlatBelow) .^ (-o.Exponent);
if withPeak
    P = P .* 10 .^ (o.PeakHeight * exp(-(f - o.PeakFreq).^2 / (2 * o.PeakWidth^2)));
end
if isfinite(o.Floor)
    P = P + o.Floor ^ (-o.Exponent);
end
P(1) = 0;                                        % no DC
C = sqrt(P / 2) .* complex(randn(rs, nh, o.N), randn(rs, nh, o.N));
if mod(nb, 2) == 0
    C(end, :) = sqrt(P(end)) * randn(rs, 1, o.N); % real Nyquist bin
end
F = zeros(nb, o.N); F(1:nh, :) = C;
Y = ifft(F, 'symmetric');                        % uses the first half only
end


function x = rossler_x(nb, fb, N, peakFreq, rs)
% x of the Rossler system, [nb x N], one random initial state per signal
a = .2; b = .2; c = 5.7;
fr = rossler_freq(a, b, c);                      % cycles per time unit
h  = peakFreq / fr / fb / 2;                     % two RK4 steps per sample
s  = [randn(rs, 1, N); randn(rs, 1, N); zeros(1, N)];
for k = 1:round(200 / h), s = rk4(s, h, a, b, c); end   % burn-in
x = zeros(nb, N);
for i = 1:nb
    s = rk4(rk4(s, h, a, b, c), h, a, b, c);
    x(i, :) = s(1, :);
end
end


function s = rk4(s, h, a, b, c)
k1 = rossler(s, a, b, c);
k2 = rossler(s + h/2 * k1, a, b, c);
k3 = rossler(s + h/2 * k2, a, b, c);
k4 = rossler(s + h * k3, a, b, c);
s  = s + h/6 * (k1 + 2*k2 + 2*k3 + k4);
end


function d = rossler(s, a, b, c)
d = [-s(2,:) - s(3,:); s(1,:) + a*s(2,:); b + s(3,:) .* (s(1,:) - c)];
end


function fr = rossler_freq(a, b, c)
% Mean frequency of x (cycles per time unit), from its upward zero crossings
persistent cache
if ~isempty(cache), fr = cache; return, end
h = .01; s = [1; 1; 0];
for k = 1:20000, s = rk4(s, h, a, b, c); end
n = 400000; x = zeros(1, n);
for k = 1:n, s = rk4(s, h, a, b, c); x(k) = s(1); end
up = find(x(1:end-1) < 0 & x(2:end) >= 0);
fr = (numel(up) - 1) / ((up(end) - up(1)) * h);
cache = fr;
end


function Y = fir_zero_phase(Y, fs, fc, type)
% Windowed-sinc FIR (Hamming) with pop_eegfiltnew's transition band: its
% magnitude response with zero phase, as a linear-phase FIR with its delay
% removed. Circular (by FFT) over the padded signal.
switch type
    case 'low'
        df = min(max(fc / 4, 2), fs/2 - fc);
        fcut = fc + df/2;                         % -6 dB point
    case 'high'
        df = min(max(fc / 4, 2), fc);
        fcut = fc - df/2;
end
ord = 2 * ceil(3.3 * fs / df / 2);
if ord + 1 > size(Y, 1), error('simulate_eeg: the %g-Hz filter is longer than the signal.', fc); end
bf  = fir1(ord, fcut / (fs/2), type);
H   = abs(fft(bf(:), size(Y, 1)));
Y   = real(ifft(fft(Y) .* H));
end
