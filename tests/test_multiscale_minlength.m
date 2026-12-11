classdef test_multiscale_minlength < matlab.unittest.TestCase
% The minimum-length rule shared by the multiscale entropy functions: an
% entropy is reported only when the series it is estimated from is long
% enough for StableMinBins (default 100); below it the value is NaN, with one
% warning listing the scales, or a distinct warning when no value is left.
% A series of n points counts n - m*(tau-1): its m+1 templates (n - m*tau, in
% compute_SampEn, fuzz_engine_raw and the RCmvMFE engine alike) plus m, which
% is n when tau = 1.
%
%   Entropies of separate series, averaged or single: each series counts
%     MSE, MFE          one series of floor(N/s) points
%     CMFE              each of the s offset series (the last is the shortest)
%     mMSE 'none'       one series of floor(N/s) points
%     mMSE 'average'    each starting point, floor(N/s) points
%   Counts pooled over the offsets before the log: all points count together
%     RCMFE, RCmvMFE    sum over the s offsets of floor((N-j)/s), j = 0..s-1
%     mMSE 'pooled'     s starting points of floor(N/s) points
%
%   runtests('tests/test_multiscale_minlength.m')
%
% Expected NaN scales, m = 2, scales 2:12, worked out by hand:
%   N = 600, tau = 1
%     StableMinBins 100
%       one series:   floor(600/s) = 100 at s = 6, 85 at s = 7     -> NaN at 7:12
%       CMFE:         floor((601-s)/s) = 119 at s = 5, 99 at s = 6 -> NaN at 6:12
%       RCMFE/RCmvMFE: 601-s >= 589, mMSE 'pooled': s*floor(600/s) >= 594 -> none
%     StableMinBins 595
%       one series and CMFE: at most 300 points       -> NaN at 2:12, no value at all
%       RCMFE/RCmvMFE: 601-s < 595 from s = 7         -> NaN at 7:12
%       mMSE 'pooled': s*floor(600/s) = 600 600 600 600 600 595 600 594 600 594 600
%                      for s = 2..12                  -> NaN at 9 and 11
%   tau = 2 (counts minus 2 per series) and tau = 5 (minus 8), threshold between
%   the point count and the template count (points - m*tau):
%     one series, tau 2, N = 600: s = 6 has 100 points, 96 templates, counts 98
%                                                     -> NaN at 6:12 (tau 1: 7:12)
%     one series, tau 5, N = 630: s = 6 has 105 points, 95 templates, counts 97
%                                                     -> NaN at 6:12 (tau 1: 7:12)
%     CMFE, tau 2, N = 606: shortest offset at s = 6 has 100 points, counts 98
%                                                     -> NaN at 6:12 (tau 1: 7:12)
%     CMFE, tau 5, N = 630: shortest offset at s = 6 has 104 points, counts 96
%                                                     -> NaN at 6:12 (tau 1: 7:12)
%     RCMFE/RCmvMFE, N = 600, pooled count 601 - s - 2s (tau 2) or 601 - s - 8s (tau 5)
%       tau 2, StableMinBins 595: 595 at s = 2, 592 at s = 3 -> NaN at 3:12 (tau 1: 7:12)
%       tau 5, StableMinBins 580: 583 at s = 2, 574 at s = 3 -> NaN at 3:12 (tau 1: none)
%     mMSE 'pooled', N = 600, s*(floor(600/s) - 2) or s*(floor(600/s) - 8)
%       tau 2, 595: 596 at s = 2, 594 at s = 3, below after -> NaN at 3:12 (tau 1: [9 11])
%       tau 5, 580: 584 at s = 2, 576 at s = 3, below after -> NaN at 3:12 (tau 1: none)
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    properties (Constant)
        Fs     = 256;
        N      = 600;
        Scales = 2:12;
    end

    properties (TestParameter)
        % nan100/nan595: tau 1, N = 600; need595: shortest data giving a value
        % at StableMinBins 595 when none is left (2*595, CMFE 2*596 - 1)
        % tau2/tau5: {tau, N, StableMinBins, NaN scales, NaN scales at tau 1}
        cfg = struct( ...
            'MSE',          struct('fn', 'MSE',     'args', {{}}, 'nan100', 7:12, 'nan595', 2:12, 'need595', 1190, ...
                                   'tau2', {{2, 600, 100, 6:12, 7:12}}, 'tau5', {{5, 630, 100, 6:12, 7:12}}), ...
            'MFE',          struct('fn', 'MFE',     'args', {{}}, 'nan100', 7:12, 'nan595', 2:12, 'need595', 1190, ...
                                   'tau2', {{2, 600, 100, 6:12, 7:12}}, 'tau5', {{5, 630, 100, 6:12, 7:12}}), ...
            'CMFE',         struct('fn', 'CMFE',    'args', {{}}, 'nan100', 6:12, 'nan595', 2:12, 'need595', 1191, ...
                                   'tau2', {{2, 606, 100, 6:12, 7:12}}, 'tau5', {{5, 630, 100, 6:12, 7:12}}), ...
            'RCMFE',        struct('fn', 'RCMFE',   'args', {{}}, 'nan100', [],   'nan595', 7:12, 'need595', [], ...
                                   'tau2', {{2, 600, 595, 3:12, 7:12}}, 'tau5', {{5, 600, 580, 3:12, []}}), ...
            'RCmvMFE',      struct('fn', 'RCmvMFE', 'args', {{}}, 'nan100', [],   'nan595', 7:12, 'need595', [], ...
                                   'tau2', {{2, 600, 595, 3:12, 7:12}}, 'tau5', {{5, 600, 580, 3:12, []}}), ...
            'mMSE_none',    struct('fn', 'mMSE',    'args', {{'filter_mode', 'none', 'TimeWin', []}}, ...
                                   'nan100', 7:12, 'nan595', 2:12, 'need595', 1190, ...
                                   'tau2', {{2, 600, 100, 6:12, 7:12}}, 'tau5', {{5, 630, 100, 6:12, 7:12}}), ...
            'mMSE_average', struct('fn', 'mMSE',    'args', {{'StartPoints', 'average', 'TimeWin', []}}, ...
                                   'nan100', 7:12, 'nan595', 2:12, 'need595', 1190, ...
                                   'tau2', {{2, 600, 100, 6:12, 7:12}}, 'tau5', {{5, 630, 100, 6:12, 7:12}}), ...
            'mMSE_pooled',  struct('fn', 'mMSE',    'args', {{'TimeWin', []}}, ...
                                   'nan100', [],   'nan595', [9 11], 'need595', [], ...
                                   'tau2', {{2, 600, 595, 3:12, [9 11]}}, 'tau5', {{5, 600, 580, 3:12, []}}));
        tauCase = {'tau2', 'tau5'};
    end

    properties
        X     % 3 x 600 signal
        X630  % 3 x 630 signal, for the tau cases (prefixes of it)
    end

    methods (TestClassSetup)
        function make_signal(tc)
            tc.X    = multiscale_signal(tc.N, tc.Fs, 11);
            tc.X630 = multiscale_signal(630, tc.Fs, 12);
        end
    end

    methods (Test)
        function nan_scales_at_default_threshold(tc, cfg)
            out = check_nan_scales(tc, cfg, tc.X, tc.Scales, cfg.nan100, {}, []);
            % the default is StableMinBins = 100 in every function
            same = run_measure(cfg.fn, tc.X, cfg.args{:}, 'scales', tc.Scales, 'StableMinBins', 100);
            tc.verifyTrue(isequaln(out{1}, same{1}), 'default StableMinBins is not 100');
        end

        function nan_scales_at_595(tc, cfg)
            check_nan_scales(tc, cfg, tc.X, tc.Scales, cfg.nan595, {'StableMinBins', 595}, cfg.need595);
        end

        function templates_counted_at_tau(tc, cfg, tauCase)
            % the threshold sits between the point count and the template count
            c = cfg.(tauCase);
            [tau, n, smb, expected, atTau1] = c{:};
            Xn = tc.X630(:, 1:n);
            check_nan_scales(tc, cfg, Xn, tc.Scales, expected, {'tau', tau, 'StableMinBins', smb}, []);
            check_nan_scales(tc, cfg, Xn, tc.Scales, atTau1, {'tau', 1, 'StableMinBins', smb}, []);
        end

        function cap_still_drops_scales(tc, cfg)
            % MinSamplesPerBin (4) still removes scales: 600/151 < 4
            out = tc.verifyWarning(@() run_measure(cfg.fn, tc.X, cfg.args{:}, 'scales', [2 151]), ...
                ['compute_' cfg.fn ':ReducingScales']);
            tc.verifyEqual(scale_values(out), 2);
        end

        function shortest_length_in_the_warning(tc)
            % The length named by the all-NaN warning gives a value, one sample
            % less gives none (StableMinBins 595 at scale 2; RCMFE at tau 5:
            % pooled count (N-1) - 2*8 reaches 595 at N = 612)
            Y = multiscale_signal(1200, tc.Fs, 13);
            cases = {'MSE', {}, 1190; 'CMFE', {}, 1191; 'mMSE', {'filter_mode', 'none', 'TimeWin', []}, 1190; ...
                     'RCMFE', {'tau', 5}, 612};
            for i = 1:size(cases, 1)
                args = [cases{i,2}, {'scales', 2, 'StableMinBins', 595}];
                need = cases{i,3};
                ok = run_measure(cases{i,1}, Y(:, 1:need), args{:});
                tc.verifyTrue(all(isfinite(ok{1})), sprintf('%s: no value with %d samples', cases{i,1}, need));
                lastwarn('', '');
                no = run_measure(cases{i,1}, Y(:, 1:need-1), args{:});
                [msg, id] = lastwarn;
                tc.verifyTrue(all(isnan(no{1})), sprintf('%s: a value with %d samples', cases{i,1}, need-1));
                tc.verifyEqual(id, ['compute_' cases{i,1} ':AllScalesShort']);
                tc.verifySubstring(msg, sprintf('at least %d', need));
            end
        end

        function no_value_left_warns_distinctly(tc)
            % defaults on very short data: all NaN, a warning naming the data
            % length and the shortest that gives a value, and no error
            Y = multiscale_signal(128, tc.Fs, 14);   % 0.5 s
            cases = {
                'MSE',     {},                         128, 200   % 2*100
                'MFE',     {},                         128, 200
                'CMFE',    {},                         128, 201   % 2*101 - 1
                'mMSE',    {'filter_mode', 'none'},    128, 200
                'mMSE',    {'StartPoints', 'average'}, 128, 200
                'RCMFE',   {},                          60, 101   % (N-1) >= 100 at s = 2
                'RCmvMFE', {},                          60, 100   % N >= 100 at s = 1
                'mMSE',    {},                          60, 100   % 2*floor(N/2) >= 100
                };
            for i = 1:size(cases, 1)
                lastwarn('', '');
                out = run_default(cases{i,1}, Y(:, 1:cases{i,3}), cases{i,2}{:});
                [msg, id] = lastwarn;
                label = sprintf('%s %s', cases{i,1}, strjoin(cellfun(@char, cases{i,2}, 'UniformOutput', false), ' '));
                tc.verifyTrue(all(isnan(out{1}), 'all'), [label ': not all NaN']);
                tc.verifyEqual(id, ['compute_' cases{i,1} ':AllScalesShort'], label);
                tc.verifySubstring(msg, sprintf('%d samples', cases{i,3}), label);
                tc.verifySubstring(msg, sprintf('at least %d', cases{i,4}), label);
            end
        end

        function short_data_defaults_against_v22(tc)
            % Defaults on 8 s at 256 Hz (2048 samples). v2.2 computed CMFE and
            % mMSE 'average' down to 4 points per series; the rule now leaves
            % NaN where a series has fewer than 100: CMFE where
            % floor((2049-s)/s) < 100, mMSE 'average' where floor(2048/s) < 100,
            % i.e. from s = 21 for both. Elsewhere the values are v2.2's, exactly.
            B = load(fullfile(fileparts(mfilename('fullpath')), 'baseline_multiscale_8s.mat'));
            tc.verifyEqual(multiscale_signal(2048, 256, 7), B.X8, 'AbsTol', 1e-12);
            n = size(B.X8, 2);
            q = {'Parallel', false, 'Progress', false};
            [E, s] = compute_CMFE(B.X8, q{:});
            short = floor((n - s + 1) ./ s) < 100;
            tc.verifyEqual(s(find(short, 1)), 21);
            check_against(tc, E, B.CMFE{1}, short, 'CMFE');
            [E, ~, info] = compute_mMSE(B.X8, 'Fs', 256, 'StartPoints', 'average', q{:});
            short = floor(n ./ info.scales) < 100;
            tc.verifyEqual(info.scales(find(short, 1)), 21);
            check_against(tc, E, B.mMSE_average{1}, short, 'mMSE average');
        end

        function mMSE_time_windows(tc)
            % 10 s, 2-s windows: W = round(512/s) = 256 171 128 102 85 73 64 for s = 2..8.
            % Per series ('none', 'average') the windows are NaN from s = 6;
            % pooled, s*W >= 510, none are.
            X10 = multiscale_signal(2560, tc.Fs, 11);
            modes = {{'filter_mode', 'none'}, 6:8; {'StartPoints', 'average'}, 6:8; {}, []};
            for i = 1:size(modes, 1)
                lastwarn('', '');
                out = run_measure('mMSE', X10, modes{i,1}{:}, 'scales', 2:8, 'TimeWin', 2);
                [msg, id] = lastwarn;
                T = out{3}.mse_time;          % channels x scales x windows
                short = ismember(2:8, modes{i,2});
                label = sprintf('mMSE %s', strjoin(cellfun(@char, modes{i,1}, 'UniformOutput', false), ' '));
                tc.verifyTrue(all(isnan(T(:, short, :)), 'all'), [label ': short windows not NaN']);
                tc.verifyFalse(any(isnan(T(:, ~short, :)), 'all'), [label ': windows NaN above the threshold']);
                tc.verifyFalse(any(isnan(out{1}), 'all'), [label ': whole-recording value NaN']);
                if isempty(modes{i,2})
                    tc.verifyNotEqual(id, 'compute_mMSE:ShortSeries', label);
                else
                    tc.verifyEqual(id, 'compute_mMSE:ShortSeries', label);
                    tc.verifySubstring(msg, ['time windows at scales ' mat2str(modes{i,2})], label);
                end
            end
        end
    end
end

% ========================================================================
function out = check_nan_scales(tc, cfg, X, scales, expected, extra, need)
% NaN exactly at the expected scales (all channels), values elsewhere, and
% one warning: ShortSeries naming those scales, or AllScalesShort (with the
% shortest length need, when given) when no value is left
lastwarn('', '');
out = run_measure(cfg.fn, X, cfg.args{:}, 'scales', scales, extra{:});
[msg, wid] = lastwarn;
E = out{1};
short = ismember(scales, expected);
label = sprintf('%s %s', cfg.fn, strjoin(cellfun(@num2str, [cfg.args, extra], 'UniformOutput', false), ' '));
tc.verifyEqual(scale_values(out), scales, [label ': scales were dropped instead of set to NaN']);
tc.verifyTrue(all(isnan(E(:, short)), 'all'), sprintf('%s: not NaN at %s', label, mat2str(scales(short))));
tc.verifyFalse(any(isnan(E(:, ~short)), 'all'), sprintf('%s: NaN outside %s', label, mat2str(expected)));
if isempty(expected)
    tc.verifyFalse(any(strcmp(wid, strcat(['compute_' cfg.fn ':'], {'ShortSeries', 'AllScalesShort'}))), ...
        [label ': unexpected warning ' wid]);
elseif all(short)
    tc.verifyEqual(wid, ['compute_' cfg.fn ':AllScalesShort'], label);
    tc.verifySubstring(msg, sprintf('%d samples', size(X, 2)), label);
    if ~isempty(need), tc.verifySubstring(msg, sprintf('at least %d', need), label); end
else
    tc.verifyEqual(wid, ['compute_' cfg.fn ':ShortSeries'], label);
    tc.verifySubstring(msg, mat2str(expected), label);
end
end

function check_against(tc, E, ref, short, label)
% NaN where the rule says, finite elsewhere and equal to the reference
tc.verifyTrue(all(isnan(E(:, short)), 'all'), [label ': not NaN below the rule']);
tc.verifyTrue(all(isfinite(E(:, ~short)), 'all'), [label ': not finite above the rule']);
tc.verifyTrue(all(isfinite(ref(:, ~short)), 'all'), [label ': v2.2 reference not finite']);
d = abs(E(:, ~short) - ref(:, ~short));
tc.verifyTrue(isequal(E(:, ~short), ref(:, ~short)), sprintf('%s differs from v2.2, max |diff| %g', label, max(d(:))));
end

function out = run_measure(name, X, varargin)
% Outputs of one measure as a cell, serial and silent unless overridden.
% r = 0.3: with 100 points and r = 0.15 of the scale-wise SD, an mMSE series
% can have no template match at all, which is NaN for a reason other than
% its length.
out = run_default(name, X, 'r', 0.3, varargin{:});
end

function out = run_default(name, X, varargin)
% Outputs of one measure as a cell, serial and silent, otherwise default
q = {'Parallel', false, 'Progress', false};
switch name
    case 'MSE',     f = @compute_MSE;     n = 3; extra = {};
    case 'MFE',     f = @compute_MFE;     n = 3; extra = {};
    case 'CMFE',    f = @compute_CMFE;    n = 2; extra = {};
    case 'RCMFE',   f = @compute_RCMFE;   n = 2; extra = {};
    case 'RCmvMFE', f = @compute_RCmvMFE; n = 2; extra = {};
    case 'mMSE',    f = @compute_mMSE;    n = 3; extra = {'Fs', 256};
end
out = cell(1, n);
[out{:}] = f(X, extra{:}, q{:}, varargin{:});
end

function sc = scale_values(out)
% Numeric scale factors (mMSE returns labels and keeps the values in info)
sc = out{2};
if iscell(sc), sc = out{3}.scales; end
end

function X = multiscale_signal(nSamp, fs, seed)
% 3 channels of 1/f noise (unit SD) plus a 10-Hz sine of rising amplitude,
% as in test_multiscale_scales
prev = rng;
rng(seed, 'twister');
f = (0:nSamp-1)' * fs / nSamp;
f(f > fs/2) = fs - f(f > fs/2);          % two-sided frequency of each FFT bin
g = 1 ./ sqrt(max(f, fs/nSamp));         % amplitude 1/sqrt(f): power 1/f
t = (0:nSamp-1) / fs;
X = zeros(3, nSamp);
for c = 1:3
    y = real(ifft(fft(randn(nSamp, 1)) .* g));
    X(c,:) = y.' / std(y) + (0.5 + 0.25*c) * sin(2*pi*10*t + c);
end
rng(prev);
end
