classdef test_rate_length_warnings < matlab.unittest.TestCase
% ascent_compute's warnings on the sampling rate ('ascent:samplingRate', once per
% rate and session) and the data length ('ascent:shortData'). Needs EEGLAB.

    properties
        base = {'vis', false, 'parallel', false, 'progress', false, 'save', 'never', 'spectralcovariates', false};
    end

    methods (TestClassSetup)
        function setup(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'functions')));
            tc.assumeTrue(exist('eeg_emptyset', 'file') == 2, 'EEGLAB is not on the path');
            tc.assertTrue(startsWith(which('ascent_compute'), root), 'another copy of ascent_compute shadows this one');
        end
    end

    methods (TestMethodSetup)
        function reset(~)
            clear ascent_compute   % the once-per-rate memory
        end
    end

    methods (Test)
        function rate_warning_once(tc)
            X = simulate_eeg('alpha', 512, 25, 'N', 2, 'Seed', 1);
            w = run(tc, X, 512, {'measure', 'SampEn'});
            tc.verifyEqual(nnz(contains(w, 'depend on the sampling rate')), 1);
            w = run(tc, X, 512, {'measure', 'FuzzEn'});
            tc.verifyFalse(any(contains(w, 'sampling rate')), 'second call at the same rate');
        end

        function no_rate_warning(tc)
            X = simulate_eeg('alpha', [256 512], 25, 'N', 2, 'Seed', 1);
            w = run(tc, X{1}, 256, {'measure', 'SampEn'});
            tc.verifyFalse(any(contains(w, 'sampling rate')), '256 Hz');
            w = run(tc, X{2}, 512, {'measure', 'MFE', 'num_scales', 5, 'timebase', 256});
            tc.verifyFalse(any(contains(w, 'depend on the sampling rate')), 'MFE with timebase');
            w = run(tc, X{2}, 512, {'measure', 'Aperiodic'});
            tc.verifyFalse(any(contains(w, 'depend on the sampling rate')), 'Aperiodic');
        end

        function timebase_does_not_silence_all(tc)
            % measures for which 'timebase' did not come close keep the warning
            X = simulate_eeg('alpha', 512, 25, 'N', 2, 'Seed', 1);
            w = run(tc, X, 512, {'measure', 'SampEn', 'timebase', 256});
            tc.verifyEqual(nnz(contains(w, 'depend on the sampling rate')), 1, 'SampEn');
            clear ascent_compute
            w = run(tc, X, 512, {'measure', 'RCMFE', 'coarsing', 'sd', 'num_scales', 5, 'timebase', 256});
            tc.verifyEqual(nnz(contains(w, 'depend on the sampling rate')), 1, 'RCMFE sd');
            % nor do rates other than 2 or 4 times the timebase (mMSE: 2 only)
            clear ascent_compute
            X5 = simulate_eeg('alpha', 500, 25, 'N', 2, 'Seed', 1);
            w = run(tc, X5, 500, {'measure', 'MFE', 'num_scales', 5, 'timebase', 256});
            tc.verifyEqual(nnz(contains(w, 'depend on the sampling rate')), 1, 'MFE 500 Hz');
            clear ascent_compute
            X1 = simulate_eeg('alpha', 1024, 25, 'N', 2, 'Seed', 1);
            w = run(tc, X1, 1024, {'measure', 'mMSE', 'num_scales', 5, 'timebase', 256});
            tc.verifyEqual(nnz(contains(w, 'depend on the sampling rate')), 1, 'mMSE 1024 Hz');
        end

        function silenced_warning_not_used_up(tc)
            X = simulate_eeg('alpha', 512, 25, 'N', 2, 'Seed', 1);
            ws = warning('off', 'ascent:samplingRate');
            run(tc, X, 512, {'measure', 'SampEn'});
            warning(ws);
            w = run(tc, X, 512, {'measure', 'SampEn'});
            tc.verifyEqual(nnz(contains(w, 'depend on the sampling rate')), 1);
        end

        function short_data(tc)
            X = simulate_eeg('alpha', 256, 25, 'N', 2, 'Seed', 1);
            w = run(tc, X(:, 1:10*256), 256, {'measure', 'SampEn'});
            tc.verifyEqual(nnz(contains(w, 's of data')), 1, '10 s');
            w = run(tc, X, 256, {'measure', 'SampEn'});
            tc.verifyFalse(any(contains(w, 's of data')), '25 s');
            w = run(tc, X(:, 1:10*256), 256, {'measure', 'FracDim'});
            tc.verifyFalse(any(contains(w, 's of data')), 'FracDim has its own length caveat');
        end

        function coarse_series(tc)
            % 60 s at 256 Hz = 15360 samples: 15360/s < 900 from s = 18
            X = simulate_eeg('alpha', 256, 60, 'N', 1, 'Seed', 1);
            w = run(tc, X, 256, {'measure', 'MSE', 'num_scales', 20});
            tc.verifyEqual(nnz(contains(w, 'from scale 18,')), 1);
            w = run(tc, X, 256, {'measure', 'MSE', 'num_scales', 15});
            tc.verifyFalse(any(contains(w, 'coarse-grained series')), '15 scales');
            w = run(tc, X, 256, {'measure', 'MFE', 'num_scales', 20});
            tc.verifyFalse(any(contains(w, 'coarse-grained series')), 'MFE');
            % only computed scales are named: MSE starts at scale 2 by default
            w = run(tc, X(:, 1:800), 256, {'measure', 'MSE', 'num_scales', 5});
            tc.verifyEqual(nnz(contains(w, 'from scale 2,')), 1, 'MSE 800 samples');
        end
    end
end

function w = run(tc, X, fs, args)
EEG = eeg_emptyset(); EEG.data = X; EEG.srate = fs; [EEG.nbchan, EEG.pnts] = size(X); EEG.trials = 1;
EEG.xmin = 0; EEG.xmax = (EEG.pnts-1)/fs; EEG.times = (0:EEG.pnts-1)/fs*1000; EEG.ref = 'average';
EEG.chanlocs = struct('labels', arrayfun(@(k) sprintf('S%d', k), 1:EEG.nbchan, 'UniformOutput', false));
args = [args, tc.base];
txt = evalc('ascent_compute(EEG, args{:});');
w = regexp(txt, 'Warning: [^\n]*', 'match');
end
