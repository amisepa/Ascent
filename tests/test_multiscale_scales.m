classdef test_multiscale_scales < matlab.unittest.TestCase
% Explicit scale lists ('scales') of the multiscale entropy functions, their
% input checks, and their default outputs against the v2.2 baseline.
%
%   runtests('tests/test_multiscale_scales.m')
%
% Needs the plugin folder and its functions/ on the path. The baseline file
% tests/baseline_multiscale.mat holds the input signal and the default
% outputs of the v2.2 code (commit ebecf8c, 'Parallel' false); the signal is
% multiscale_signal(5120, 256, 42) below, 3 channels of 1/f noise plus 10 Hz.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    properties (TestParameter)
        measure = {'MSE', 'MFE', 'CMFE', 'RCMFE', 'RCmvMFE', 'mMSE'};
    end

    properties (Constant)
        Fs  = 256;
        Sub = [2 5 9 17];   % subset of the 17-scale runs
        Big = 600;          % beyond the cap on 2048 samples (2048/4 = 512)
    end

    properties
        Base   % baseline file contents
        Xs     % 3 x 2048 signal (8 s) for the list tests
        Full   % 17-scale default runs on Xs, one cell of outputs per measure
    end

    methods (TestClassSetup)
        function load_and_run(tc)
            tc.Base = load(fullfile(fileparts(mfilename('fullpath')), 'baseline_multiscale.mat'));
            tc.Xs   = multiscale_signal(2048, tc.Fs, 7);
            tc.Full = struct();
            names = {'MSE', 'MFE', 'CMFE', 'RCMFE', 'RCmvMFE', 'mMSE'};
            for k = 1:numel(names)
                tc.Full.(names{k}) = run_short(names{k}, tc.Xs, 'num_scales', 17);
            end
        end
    end

    methods (Test)
        function default_matches_v22_baseline(tc, measure)
            out = tc.verifyWarningFree(@() run_measure(measure, tc.Base.X));
            ref = tc.Base.(measure);
            for k = 1:numel(ref)
                if isstruct(ref{k})   % mMSE info: every v2.2 field, unchanged
                    fn = fieldnames(ref{k});
                    for j = 1:numel(fn)
                        verify_same(tc, out{k}.(fn{j}), ref{k}.(fn{j}), sprintf('%s info.%s', measure, fn{j}));
                    end
                else
                    verify_same(tc, out{k}, ref{k}, sprintf('%s output %d', measure, k));
                end
            end
        end

        function baseline_signal_is_reproducible(tc)
            tc.verifyEqual(multiscale_signal(5120, 256, 42), tc.Base.X, 'AbsTol', 1e-12);
        end

        function full_list_equals_default(tc, measure)
            ref = tc.Full.(measure);
            out = tc.verifyWarningFree(@() run_short(measure, tc.Xs, ...
                'scales', default_list(measure, 17)));
            verify_outputs(tc, out, ref, 1:numel(default_list(measure, 17)), measure);
        end

        function unsorted_repeated_list_equals_default(tc)
            list = int32([17:-1:2, 5, 5, 2]');   % column, integer class, repeats
            out = run_measure('MSE', tc.Xs, 'scales', list);
            verify_outputs(tc, out, tc.Full.MSE, 1:16, 'MSE');
        end

        function subset_equals_columns(tc, measure)
            full = default_list(measure, 17);
            [~, idx] = ismember(tc.Sub, full);
            out = tc.verifyWarningFree(@() run_short(measure, tc.Xs, 'scales', tc.Sub));
            verify_outputs(tc, out, tc.Full.(measure), idx, measure);
            if any(strcmp(measure, {'MSE', 'MFE'}))   % CI is the sum over the scales used
                verify_same(tc, out{3}, sum(out{1}, 2, 'omitnan'), [measure ' CI']);
            end
        end

        function too_coarse_scale_is_dropped(tc, measure)
            out = tc.verifyWarning(@() run_short(measure, tc.Xs, 'scales', [2 5 tc.Big]), ...
                ['compute_' measure ':ReducingScales']);
            [~, idx] = ismember([2 5], default_list(measure, 17));
            verify_outputs(tc, out, tc.Full.(measure), idx, measure);
        end

        function invalid_lists_error(tc, measure)
            bad = {[2 3.5], [0 2], -1, [2 NaN], [2 Inf], [2 3; 4 5], 'abc', true, 2+1i};
            for b = 1:numel(bad)
                tc.verifyError(@() run_measure(measure, tc.Xs, 'scales', bad{b}), ...
                    'MATLAB:InputParser:ArgumentFailedValidation', ...
                    sprintf('%s accepted scales = %s', measure, mat2str(bad{b})));
            end
        end

        function no_scale_left_errors(tc, measure)
            tc.verifyError(@() run_measure(measure, tc.Xs, 'scales', 5000), ['compute_' measure ':NoScales']);
        end

        function spread_scale1_dropped_from_list(tc, measure)
            % SD or variance of a single sample: scale 1 is dropped, the rest
            % equals the same run without it
            args = {'coarsing', 'std'};
            if strcmp(measure, 'mMSE'), args = [args, {'filter_mode', 'none', 'TimeWin', []}]; end
            ref = run_measure(measure, tc.Xs, args{:}, 'scales', [2 3]);
            out = tc.verifyWarning(@() run_measure(measure, tc.Xs, args{:}, 'scales', [1 2 3]), ...
                ['compute_' measure ':Scale1Dropped']);
            verify_same(tc, out{1}, ref{1}, [measure ' entropy']);
            verify_same(tc, scale_values(out), [2 3], [measure ' scales']);
        end

        function spread_scale1_ignored_with_IncludeScale1(tc)
            % MSE and MFE used to put plain SampEn/FuzzEn at scale 1 for 'std'/'var'
            for name = {'MSE', 'MFE'}
                for stat = {'std', 'sd', 'var'}
                    ref = run_measure(name{1}, tc.Xs, 'coarsing', stat{1}, 'num_scales', 4);
                    out = tc.verifyWarning(@() run_measure(name{1}, tc.Xs, 'coarsing', stat{1}, ...
                        'num_scales', 4, 'IncludeScale1', true), ['compute_' name{1} ':Scale1Dropped']);
                    verify_outputs(tc, out, ref, 1:3, name{1});
                end
            end
        end

        function short_data_errors(tc)
            % No scale left on the num_scales path: a clear error, also with
            % Progress on (it used to be an index error there, or an empty result)
            tiny = tc.Xs(:, 1:7);
            for name = {'MSE', 'MFE'}
                id = ['compute_' name{1} ':NoScales'];
                tc.verifyError(@() run_measure(name{1}, tiny), id);
                tc.verifyError(@() run_measure(name{1}, tiny, 'Progress', true), id);
                tc.verifyError(@() run_measure(name{1}, tc.Xs, 'num_scales', 1), id);
            end
        end

        function mMSE_parser_rejects_unknown_statistic(tc)
            % The input parser stops an unknown statistic; the UnknownCoarsing
            % errors inside compute_mMSE sit behind it and cannot be reached
            % from outside, so this checks the parser only.
            tc.verifyError(@() compute_mMSE(tc.Xs, 'Fs', tc.Fs, 'filter_mode', 'none', ...
                'coarsing', 'mode', 'Parallel', false, 'Progress', false), ...
                'MATLAB:InputParser:ArgumentFailedValidation');
        end

        function parallel_equals_serial(tc)
            % The parallel paths on a 2-worker pool (skipped when none can
            % start): every output equal to the serial one within 1e-15, with
            % the same NaN pattern. 1200 samples leave NaN scales through
            % StableMinBins (RCMFE, RCmvMFE: pooled 1201-s < 1195 from s = 7).
            start_test_pool(tc);
            % the workers resolve the same functions as the client
            fdir = fileparts(which('compute_MSE'));
            wait(parfevalOnAll(@addpath, 0, fdir, '-begin'));
            w = fetchOutputs(parfevalOnAll(@which, 1, 'compute_MSE'), 'UniformOutput', false);
            for i = 1:numel(w)
                tc.assertEqual(w{i}, which('compute_MSE'), 'a worker uses other functions');
            end
            X = tc.Xs(:, 1:1200);
            cases = {
                'MSE',     {'scales', 2:14}
                'MFE',     {'scales', 2:14}
                'CMFE',    {'scales', 2:14}
                'RCMFE',   {'scales', [2 6 8], 'StableMinBins', 1195}
                'RCmvMFE', {'scales', [1 2 6 8], 'StableMinBins', 1195}   % offsets in parallel from s = 6
                'mMSE',    {'scales', 2:14, 'StartPoints', 'average', 'TimeWin', 2}
                'mMSE',    {'scales', 2:14, 'TimeWin', 2, 'StableMinBins', 1195}   % 14*85 < 1195
                };
            for i = 1:size(cases, 1)
                ser = run_measure(cases{i,1}, X, cases{i,2}{:});
                par = run_measure(cases{i,1}, X, cases{i,2}{:}, 'Parallel', true);
                label = sprintf('%s %s', cases{i,1}, strjoin(cellfun(@num2str, cases{i,2}, 'UniformOutput', false), ' '));
                tc.verifyTrue(any(isnan(ser{1}(:))), [label ': no NaN scale to compare']);
                for k = 1:numel(ser)
                    if isstruct(ser{k})
                        verify_close(tc, par{k}.mse_time, ser{k}.mse_time, [label ' mse_time']);
                        tc.verifyTrue(isequaln(rmfield(par{k}, 'mse_time'), rmfield(ser{k}, 'mse_time')), [label ' info']);
                    elseif iscell(ser{k}) || k == 2   % labels, or scale factors: exact
                        tc.verifyEqual(par{k}, ser{k}, [label ' scales']);
                    else
                        verify_close(tc, par{k}, ser{k}, sprintf('%s output %d', label, k));
                    end
                end
            end
        end

        function mMSE_r_validator(tc)
            run = @(r) compute_mMSE(tc.Xs, 'Fs', tc.Fs, 'r', r, 'filter_mode', 'none', ...
                'scales', [2 3], 'TimeWin', [], 'Parallel', false, 'Progress', false);
            se = run(1.5);   % accepted like in the other measures (it used to need r < 1)
            tc.verifyTrue(all(isfinite(se(:))));
            for r = [0, -0.1, 2, 2.5]
                tc.verifyError(@() run(r), 'MATLAB:InputParser:ArgumentFailedValidation', sprintf('r = %g', r));
            end
        end
    end
end

% ========================================================================
function out = run_measure(name, X, varargin)
% Outputs of one measure as a cell, serial and silent unless overridden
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

function out = run_short(name, X, varargin)
% run_measure for the 8-s signal: 2-s windows keep mMSE time-resolved
opts = {};
if strcmp(name, 'mMSE'), opts = {'TimeWin', 2}; end
out = run_measure(name, X, opts{:}, varargin{:});
end

function list = default_list(name, S)
% Scales of a default run with num_scales = S
if strcmp(name, 'RCmvMFE'), list = 1:S; else, list = 2:S; end
end

function sc = scale_values(out)
% Numeric scale factors (mMSE returns labels and keeps the values in info)
sc = out{2};
if iscell(sc), sc = out{3}.scales; end
end

function verify_outputs(tc, out, ref, idx, name)
% out: outputs of a run on the scales ref(idx), checked column by column
verify_same(tc, out{1}, ref{1}(:, idx), [name ' entropy']);
if strcmp(name, 'mMSE')
    verify_same(tc, out{2}, ref{2}(idx), 'mMSE labels');
    info = out{3}; rinfo = ref{3};
    verify_same(tc, info.scales, rinfo.scales(idx), 'mMSE info.scales');
    verify_same(tc, info.bands, rinfo.bands(idx, :), 'mMSE info.bands');
    verify_same(tc, info.cg_len, rinfo.cg_len(idx), 'mMSE info.cg_len');
    if isfield(rinfo, 'mse_time')
        verify_same(tc, info.mse_time, rinfo.mse_time(:, idx, :), 'mMSE info.mse_time');
        verify_same(tc, info.time_sec, rinfo.time_sec, 'mMSE info.time_sec');
    end
else
    verify_same(tc, out{2}, ref{2}(idx), [name ' scales']);
    if numel(out) == 3 && isequal(idx(:).', 1:size(ref{1}, 2))   % CI over the same scales
        verify_same(tc, out{3}, ref{3}, [name ' CI']);
    end
end
end

function verify_close(tc, actual, expected, label)
% Same size and NaN pattern, finite values within 1e-15, relative above 1:
% the workers run single-threaded, so sums are rounded in another order (the
% complexity index, a sum of ~13 values near 1, differs by one ulp of ~12,
% 1.8e-15)
tc.verifySize(actual, size(expected), label);
if ~isequal(size(actual), size(expected)), return, end
tc.verifyEqual(isnan(actual), isnan(expected), [label ': NaN pattern differs']);
ok  = ~isnan(actual) & ~isnan(expected);
d   = abs(actual(ok) - expected(ok));
mag = abs(expected(ok));
d   = max([0; d(:)]);
tol = 1e-15 * max([1; mag(:)]);
tc.verifyLessThanOrEqual(d, tol, sprintf('%s: max |diff| %g', label, d));
fprintf('%-60s max |diff| %.3g (tolerance %.3g)\n', label, d, tol);
end

function start_test_pool(tc)
% A 2-worker pool with its own job storage folder (so that it cannot touch
% another session's jobs), closed at the end; the test is skipped when no
% pool can start. An open pool is used as it is.
tc.assumeNotEmpty(ver('parallel'), 'Parallel Computing Toolbox not installed');
if ~isempty(gcp('nocreate')), return, end
jsl = tempname;
try
    mkdir(jsl);
    c = parcluster('Processes');
    c.JobStorageLocation = jsl;
    c.NumWorkers = 2;
    tc.addTeardown(@() rmdir(jsl, 's'));
    pool = parpool(c, 2);
catch ME
    tc.assumeFail(['no parallel pool could start: ' ME.message]);
end
tc.addTeardown(@() delete(pool));
end

function verify_same(tc, actual, expected, label)
% Exact equality, NaN equal to NaN
tc.verifySize(actual, size(expected), label);
if isnumeric(actual) && isequal(size(actual), size(expected))
    d = abs(double(actual(:)) - double(expected(:)));
    d = max([0; d(isfinite(d))]);
    tc.verifyTrue(isequaln(actual, expected), sprintf('%s differs, max |diff| %g', label, d));
else
    tc.verifyTrue(isequaln(actual, expected), sprintf('%s differs', label));
end
end

function X = multiscale_signal(nSamp, fs, seed)
% 3 channels of 1/f noise (unit SD) plus a 10-Hz sine of rising amplitude.
% The v2.2 baseline signal is multiscale_signal(5120, 256, 42).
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
