classdef test_timescales_option < matlab.unittest.TestCase
% ascent_compute 'timescales' and 'kmax'. Needs EEGLAB on the path.

    properties
        base = {'vis', false, 'parallel', false, 'progress', false, 'save', 'never', 'spectralcovariates', false};
        X    % the same 20-s signals at 256, 512, 500 and 128 Hz
    end

    methods (TestClassSetup)
        function setup(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'functions')));
            tc.assumeTrue(exist('eeg_emptyset', 'file') == 2, 'EEGLAB is not on the path');
            tc.assertTrue(startsWith(which('ascent_compute'), root), 'another copy of ascent_compute shadows this one');
            tc.X = simulate_eeg('alpha', [256 512 500 128], 20, 'N', 3, 'Seed', 7, 'Lowpass', 45);
        end
    end

    methods (Test)
        function default_at_256(tc)
            % the default scales given as time scales at 256 Hz: identical outputs
            % (RCmvMFE includes scale 1 by default, the others start at 2)
            for ms = {'MSE', 'mMSE', 'MFE', 'CMFE', 'RCMFE', 'RCmvMFE'}
                a = run(tc, tc.X{1}, 256, {'measure', ms{1}});
                tc.verifyEqual(round(a.timescales * 256), ...
                    ifelse(strcmp(ms{1}, 'RCmvMFE'), 1:30, 2:30), [ms{1} ' default scales']);
                b = run(tc, tc.X{1}, 256, {'measure', ms{1}, 'timescales', a.timescales});
                tc.verifyEqual(b.data, a.data, ms{1});
                tc.verifyEqual(b.timescales, a.timescales, ms{1});
            end
        end

        function scales_at_512(tc)
            a = run(tc, tc.X{2}, 512, {'measure', 'MSE', 'timescales', (2:30)/256});
            b = compute_MSE(tc.X{2}, 'scales', 4:2:60, 'Parallel', false, 'Progress', false);
            tc.verifyEqual(a.data, b);
            tc.verifyEqual(a.scales, 4:2:60);
            a = run(tc, tc.X{2}, 512, {'measure', 'mMSE', 'timescales', [2 5 9]/256});
            [b, ~, info] = compute_mMSE(tc.X{2}, 'Fs', 512, 'scales', [4 10 18], 'TimeWin', [], ...
                'Parallel', false, 'Progress', false);
            tc.verifyEqual(a.data, b);
            tc.verifyEqual(info.scales, [4 10 18]);
        end

        function rounding_and_errors(tc)
            % 500 Hz: (1:30)/256 rounds within 5%, no rounding warning
            [a, w] = run(tc, tc.X{3}, 500, {'measure', 'MSE', 'timescales', (1:30)/256});
            tc.verifyEqual(a.scales, unique(round((1:30) / 256 * 500)));
            tc.verifyFalse(any(contains(w, 'whole samples')), 'unexpected rounding warning at 500 Hz');
            % 2.5 samples -> 3 (20% off): warning
            [a, w] = run(tc, tc.X{1}, 256, {'measure', 'MSE', 'timescales', [2 2.5 4]/256});
            tc.verifyEqual(a.scales, [2 3 4]);
            tc.verifyTrue(any(contains(w, 'whole samples')), 'no rounding warning');
            % 128 Hz: 7.8 and 8.0 ms both round to 1 sample: computed once, warning naming them
            [a, w] = run(tc, tc.X{4}, 128, {'measure', 'MSE', 'timescales', [.0078 .0080 .02]});
            tc.verifyEqual(a.scales, [1 3]);
            tc.verifyTrue(any(contains(w, 'computed once') & contains(w, '0.0078') & contains(w, '0.008')), ...
                'duplicate warning does not name the merged time scales');
            % shorter than one sample, or not positive
            tc.verifyError(@() run(tc, tc.X{1}, 256, {'measure', 'MSE', 'timescales', .001}), ?MException);
            tc.verifyError(@() run(tc, tc.X{1}, 256, {'measure', 'MSE', 'timescales', [-.01 .02]}), ?MException);
        end

        function kmax_option(tc)
            a = run(tc, tc.X{1}, 256, {'measure', 'HigFracDim'});
            b = run(tc, tc.X{1}, 256, {'measure', 'HigFracDim', 'kmax', 16});
            c = compute_HigFracDim(tc.X{1}, 'Kmax', 32, 'Parallel', false, 'Progress', false);
            d = run(tc, tc.X{1}, 256, {'measure', 'HigFracDim', 'kmax', 32});
            tc.verifyEqual(b.data, a.data);
            tc.verifyEqual(d.data, c);
            tc.verifyError(@() run(tc, tc.X{1}, 256, {'measure', 'HigFracDim', 'kmax', 1.5}), ?MException);
        end

        function timebase_option(tc)
            % at 512 Hz, 'timebase' 256 counts tau, Higuchi intervals and scales as at 256 Hz
            X = tc.X{2};
            a = run(tc, X, 512, {'measure', 'SampEn', 'timebase', 256});
            tc.verifyEqual(a.data, compute_SampEn(X, 'tau', 2, 'Parallel', false, 'Progress', false));
            tc.verifyEqual(a.timebase.tau, 2);
            a = run(tc, X, 512, {'measure', 'MSE', 'timebase', 256});
            tc.verifyEqual(a.data, compute_MSE(X, 'scales', 4:2:60, 'Parallel', false, 'Progress', false));
            tc.verifyEqual(a.timescales, (2:30)/256, 'AbsTol', 1e-15);
            a = run(tc, X, 512, {'measure', 'RCmvMFE', 'timebase', 256, 'num_scales', 5});
            tc.verifyEqual(a.scales, 2:2:10, 'RCmvMFE default includes scale 1');
            a = run(tc, X, 512, {'measure', 'HigFracDim', 'timebase', 256});
            tc.verifyEqual(a.data, compute_HigFracDim(X, 'Kmax', 16, 'K', 2:2:32, 'RobustFit', 'theilsen', ...
                'MinScales', 4, 'Parallel', false, 'Progress', false));
            % at 256 Hz it changes nothing
            for ms = {'SampEn', 'MSE', 'HigFracDim'}
                a = run(tc, tc.X{1}, 256, {'measure', ms{1}});
                b = run(tc, tc.X{1}, 256, {'measure', ms{1}, 'timebase', 256});
                tc.verifyEqual(b.data, a.data, ms{1});
            end
            % 500 Hz: everything rounds to whole samples as at 256 Hz times 500/256
            X5 = tc.X{3}; q = 500 / 256;
            a = run(tc, X5, 500, {'measure', 'SampEn', 'timebase', 256});
            tc.verifyEqual(a.timebase.tau, 2);
            a = run(tc, X5, 500, {'measure', 'MSE', 'timebase', 256});
            tc.verifyEqual(a.scales, unique(round((2:30) * q)));
            a = run(tc, X5, 500, {'measure', 'HigFracDim', 'timebase', 256});
            tc.verifyEqual(a.timebase.higuchi_k, unique(round((1:16) * q)));
            % IncludeScale1 with SD coarse-graining: scale 1 stays out at every rate
            a = run(tc, tc.X{2}, 512, {'measure', 'RCMFE', 'coarsing', 'std', 'IncludeScale1', true, ...
                'num_scales', 6, 'timebase', 256});
            tc.verifyEqual(a.scales, [4 6 8 10 12]);
            % no time parameter: a warning
            [~, w] = run(tc, X, 512, {'measure', 'FracDim', 'timebase', 256});
            tc.verifyTrue(any(contains(w, 'timebase')), 'no warning for FracDim');
        end

        function validation(tc)
            bad = {{'measure', 'SampEn', 'tau', Inf}, {'measure', 'SampEn', 'tau', 1.5}, ...
                   {'measure', 'SampEn', 'm', 2.5}, {'measure', 'HigFracDim', 'kmax', 3}, ...
                   {'measure', 'HigFracDim', 'kmax', Inf}, {'measure', 'MSE', 'timescales', 'abc'}, ...
                   {'measure', 'SampEn', 'timebase', -256}};
            for k = 1:numel(bad)
                tc.verifyError(@() run(tc, tc.X{1}, 256, bad{k}), ?MException, sprintf('case %d accepted', k));
            end
            [~, w] = run(tc, tc.X{1}, 256, {'measure', 'SampEn', 'kmax', 16});
            tc.verifyTrue(any(contains(w, 'kmax')), 'no warning for kmax with SampEn');
            [~, w] = run(tc, tc.X{1}, 256, {'measure', 'SampEn', 'timescales', [2 4]/256});
            tc.verifyTrue(any(contains(w, 'timescales')), 'no warning for timescales with SampEn');
        end

        function surrogates_and_history(tc)
            EEG = make_eeg(tc.X{2}, 512);
            args = [{'measure', 'MSE', 'timescales', [4 8 16]/256, 'surrogates', 2}, tc.base];
            E = []; com = ''; %#ok<NASGU>
            evalc('[E, com] = ascent_compute(EEG, args{:});');
            s = E.ascent.MSE.surrogates;
            tc.verifySize(s.values, [3 3 2]);
            tc.verifyTrue(contains(com, '''timescales'''), 'eegh command lacks timescales');
            % replaying the command gives the same result
            EEG = make_eeg(tc.X{2}, 512); E2 = []; %#ok<NASGU>
            evalc(strrep(com, 'EEG = ascent_compute', 'E2 = ascent_compute'));
            tc.verifyEqual(E2.ascent.MSE.data, E.ascent.MSE.data);
        end

        function ica_domain(tc)
            EEG = make_eeg(tc.X{2}, 512);
            rs = RandStream('mt19937ar', 'Seed', 3);
            W = randn(rs, 3); EEG.icaweights = W; EEG.icasphere = eye(3); EEG.icawinv = W \ eye(3);
            EEG.icachansind = 1:3; EEG.icaact = W * EEG.data;
            E = []; %#ok<NASGU>
            args = [{'measure', 'MSE', 'domain', 'ica', 'timescales', [2 4]/256}, tc.base];
            evalc('E = ascent_compute(EEG, args{:});');
            ref = compute_MSE(EEG.icaact, 'scales', [4 8], 'Parallel', false, 'Progress', false);
            tc.verifyEqual(E.ascent.MSE.data, ref, 'AbsTol', 1e-12);
        end
    end
end

function [out, w] = run(tc, X, fs, args)
EEG = make_eeg(X, fs);
args = [args, tc.base];
E = []; %#ok<NASGU>
lastwarn('');
txt = evalc('E = ascent_compute(EEG, args{:});');
w = regexp(txt, 'Warning: [^\n]*', 'match');
out = E.ascent.(args{2});
end

function y = ifelse(c, a, b)
if c, y = a; else, y = b; end
end

function EEG = make_eeg(X, fs)
EEG = eeg_emptyset(); EEG.data = X; EEG.srate = fs; [EEG.nbchan, EEG.pnts] = size(X); EEG.trials = 1;
EEG.xmin = 0; EEG.xmax = (EEG.pnts-1)/fs; EEG.times = (0:EEG.pnts-1)/fs*1000; EEG.ref = 'average';
EEG.chanlocs = struct('labels', arrayfun(@(k) sprintf('S%d', k), 1:EEG.nbchan, 'UniformOutput', false));
end
