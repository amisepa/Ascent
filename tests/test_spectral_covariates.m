classdef test_spectral_covariates < matlab.unittest.TestCase
% Spectral covariates saved with each measure: log band power in five bands and
% the fitted background in the alpha band. Checked on simulated signals (1/f
% noise, one channel with a 6 Hz rhythm added) and against the alpha power that
% ascent_compute already saved.
%
%   runtests('tests/test_spectral_covariates.m')
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    methods (Test)

        function bands_and_alpha_background(tc)
            EEG = sim_dataset(tc);
            [~, E] = evalc_compute(EEG, 'measure', 'SampEn', 'vis', false, 'progress', false, ...
                'save', 'never', 'parallel', false, 'spectralcovariates', true);
            cv = E.ascent.SampEn.covariates;
            tc.verifySize(cv.bandpower_log, [3 5]);
            tc.verifyTrue(all(isfinite(cv.bandpower_log), 'all'));
            tc.verifyEqual(cv.bandNames, {'delta','theta','alpha','beta','gamma'});
            tc.verifyEqual(cv.bands(3,:), cv.alphaBand);
            tc.verifyEqual(cv.bands(5,:), [30 40]);              % default 'freqrange' [1 40]
            % alpha column: same bins as alpha_raw
            tc.verifyEqual(cv.bandpower_log(:,3), log10(cv.alpha_raw), 'AbsTol', 1e-10);
            % background: raw = osc + bg, positive
            tc.verifyEqual(cv.alpha_raw, cv.alpha_osc + cv.alpha_bg, 'RelTol', 1e-10);
            tc.verifyTrue(all(cv.alpha_bg > 0));
            % the 6 Hz rhythm (channel 2) raises theta there and nowhere else
            d = cv.bandpower_log(2,:) - mean(cv.bandpower_log([1 3],:), 1);
            tc.verifyGreaterThan(d(2), 0.5);
            tc.verifyLessThan(max(abs(d([1 3 4 5]))), 0.3);
        end

        function gamma_missing_below_30_hz(tc)
            EEG = sim_dataset(tc);
            [~, E] = evalc_compute(EEG, 'measure', 'SampEn', 'vis', false, 'progress', false, ...
                'save', 'never', 'parallel', false, 'spectralcovariates', true, 'freqrange', [1 25]);
            bp = E.ascent.SampEn.covariates.bandpower_log;
            tc.verifyTrue(all(isfinite(bp(:,1:4)), 'all'));
            tc.verifyTrue(all(isnan(bp(:,5))));
        end

        function flat_channel_is_nan(tc)
            EEG = sim_dataset(tc); EEG.data(3,:) = 0;
            [~, E] = evalc_compute(EEG, 'measure', 'SampEn', 'vis', false, 'progress', false, ...
                'save', 'never', 'parallel', false, 'spectralcovariates', true);
            cv = E.ascent.SampEn.covariates;
            tc.verifyTrue(all(isnan(cv.bandpower_log(3,:))) && isnan(cv.alpha_bg(3)));
            tc.verifyTrue(all(isfinite(cv.bandpower_log(1:2,:)), 'all'));
        end

        function aperiodic_saves_alpha_background(tc)
            EEG = sim_dataset(tc);
            [~, E] = evalc_compute(EEG, 'measure', 'Aperiodic', 'vis', false, 'progress', false, ...
                'save', 'never', 'parallel', false);
            d = E.ascent.Aperiodic.data;
            tc.verifyEqual(d.alpha_raw, d.alpha_osc + d.alpha_bg, 'RelTol', 1e-10);
            tc.verifyTrue(all(d.alpha_bg > 0));
        end
    end
end

function EEG = sim_dataset(tc)
% Simulated: 1/f (brown + white) noise on 3 channels, 60 s at 256 Hz, a 6 Hz
% sinusoid added to channel 2. Seeded; test input only.
tc.assumeTrue(~isempty(which('eeg_emptyset')));
fs = 256; n = 60*fs; rng(7);
X = cumsum(randn(3, n), 2); X = X - movmean(X, fs, 2) + 3*randn(3, n);
X(2,:) = X(2,:) + 8*sin(2*pi*6*(0:n-1)/fs);
EEG = eeg_emptyset; EEG.srate = fs; EEG.pnts = n; EEG.nbchan = 3; EEG.trials = 1;
EEG.data = X; EEG.xmin = 0; EEG.xmax = (n-1)/fs; EEG.times = (0:n-1)/fs*1000;
EEG.chanlocs = struct('labels', {'Fz','Cz','Pz'}, 'X', {1 0 -1}, 'Y', {0 0 0}, 'Z', {0 1 0}); EEG.ref = 'average';
end

function [txt, E, com] = evalc_compute(EEG, varargin) %#ok<INUSD>
ws = warning('off', 'all'); c = onCleanup(@() warning(ws)); %#ok<NASGU>
[txt, E, com] = evalc('ascent_compute(EEG, varargin{:})');
end
