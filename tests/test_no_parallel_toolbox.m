classdef test_no_parallel_toolbox < matlab.unittest.TestCase
% Every measure without the Parallel Computing Toolbox: 'parallel', true falls
% back to the serial code, gives the same outputs as 'parallel', false and opens
% no pool. The toolbox is hidden by a license() that refuses it. Needs EEGLAB.

    properties
        base = {'vis', false, 'progress', false, 'save', 'never'};
        X    % 4 signals of 20 s at 256 Hz
    end

    methods (TestClassSetup)
        function setup(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'functions')));
            tc.assumeTrue(exist('eeg_emptyset', 'file') == 2, 'EEGLAB is not on the path');
            tc.assertTrue(startsWith(which('ascent_compute'), root), 'another copy of ascent_compute shadows this one');
            tc.assumeEmpty(gcp('nocreate'), 'a parallel pool is open: close it to run this test');
            fake = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            fid = fopen(fullfile(fake, 'license.m'), 'w');
            fprintf(fid, '%s\n', ...
                'function varargout = license(varargin)', ...
                'if nargin >= 2 && strcmpi(varargin{1}, ''test'') && strcmpi(varargin{2}, ''Distrib_Computing_Toolbox'')', ...
                '    varargout{1} = false; return', ...
                'end', ...
                '[varargout{1:nargout}] = builtin(''license'', varargin{:});');
            fclose(fid);
            ws = warning('off', 'MATLAB:dispatcher:nameConflict');
            tc.addTeardown(@() warning(ws));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fake));
            clear has_parallel
            tc.addTeardown(@() clear('has_parallel'));
            tc.X = simulate_eeg('alpha', 256, 20, 'N', 4, 'Seed', 3, 'Lowpass', 45);
        end
    end

    properties (TestParameter)
        measure = {'SampEn', 'FuzzEn', 'ExSEnt', 'FracDim', 'HigFracDim', 'Aperiodic', ...
            'MSE', 'mMSE', 'MFE', 'CMFE', 'RCMFE', 'mvFuzzEn', 'RCmvMFE'};
    end

    methods (Test)
        function toolbox_is_hidden(tc)
            tc.verifyFalse(has_parallel());
        end

        function serial_fallback(tc, measure)
            args = {'measure', measure};
            if any(strcmp(measure, {'MSE', 'mMSE', 'MFE', 'CMFE', 'RCMFE', 'RCmvMFE'}))
                args = [args, {'num_scales', 5}];   % RCmvMFE needs 5
            end
            covs = strcmp(measure, 'SampEn');   % the PSD and aperiodic path once
            a = run(tc, [args, {'parallel', true, 'spectralcovariates', covs}]);
            tc.verifyEmpty(gcp('nocreate'), [measure ': a pool was opened']);
            b = run(tc, [args, {'parallel', false, 'spectralcovariates', covs}]);
            tc.verifyEqual(a.data, b.data, measure);
            if covs, tc.verifyEqual(a.covariates, b.covariates, measure); end
        end
    end
end

function out = run(tc, args)
EEG = eeg_emptyset(); EEG.data = tc.X; EEG.srate = 256; [EEG.nbchan, EEG.pnts] = size(tc.X); EEG.trials = 1;
EEG.xmin = 0; EEG.xmax = (EEG.pnts-1)/256; EEG.times = (0:EEG.pnts-1)/256*1000; EEG.ref = 'average';
EEG.chanlocs = struct('labels', arrayfun(@(k) sprintf('S%d', k), 1:EEG.nbchan, 'UniformOutput', false));
E = []; %#ok<NASGU>
evalc('E = ascent_compute(EEG, args{:}, tc.base{:});');
out = E.ascent.(args{2});
end
