classdef test_lambda_rules < matlab.unittest.TestCase
% Narrowband power under both background rules (lambda = 0: a = T - b;
% lambda = 1: a/b), the censored power-law background and the crossover
% lambda* with its placement rule, checked against the Python reference
% (lambdacurve) on the same inputs: tests/lambdacurve_reference.mat, written by
% validation_lambdacurve/make_reference.py from the 64 sample-data spectra and
% from simulated ln a, ln b (named *_sim_*).
%
%   runtests('tests/test_lambda_rules.m')
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    properties
        R   % reference values
    end

    methods (TestClassSetup)
        function load_reference(tc)
            here = fileparts(mfilename('fullpath'));
            addpath(fileparts(here), fullfile(fileparts(here), 'functions'));
            tc.R = load(fullfile(here, 'lambdacurve_reference.mat'));
        end
    end

    methods (Test)

        function censored_fit_matches_lambdacurve(tc)
            R = tc.R;
            for name = {'c616', 'c625'}
                nm = name{1};
                [ex, off, info] = compute_CensoredFit(R.freqs, R.psd, 'FitRange', R.fit_range, ...
                    'Censor', R.([nm '_censor']));
                [T, a] = compute_AperiodicBandPower(R.freqs, R.psd, ex, off, R.band);
                b = T - a;
                tc.verifyEqual(T, R.([nm '_tot'])(:), 'RelTol', 1e-12);
                % same fit: the exponent to the optimizer's tolerance, band powers to rounding
                tc.verifyEqual(ex, R.([nm '_exponent'])(:), 'AbsTol', 1e-5);
                tc.verifyEqual(off, R.([nm '_offset'])(:), 'AbsTol', 1e-5);
                tc.verifyEqual(b, R.([nm '_b'])(:), 'RelTol', 1e-5);
                tc.verifyEqual(a, R.([nm '_a'])(:), 'AbsTol', 1e-5 * max(abs(R.([nm '_b'])(:))));
                % the exact minimum of the deviance is never above lambdacurve's
                tc.verifyLessThanOrEqual(info.dev - R.([nm '_dev'])(:), 1e-6 * abs(R.([nm '_dev'])(:)));
            end
        end

        function censored_fit_recovers_a_power_law(tc)
            f = 1:0.25:50;
            P = [10.^(1.3 - 1.7 * log10(f)); 10.^(0.2 - 0.8 * log10(f))];
            P(1, f >= 8 & f <= 12) = P(1, f >= 8 & f <= 12) * 3;    % a peak inside the censor window
            [ex, off] = compute_CensoredFit(f, P);
            tc.verifyEqual(ex, [1.7; 0.8], 'AbsTol', 1e-6);   % fminbnd stops at ~sqrt(eps)
            tc.verifyEqual(off, [1.3; 0.2], 'AbsTol', 1e-6);
        end

        function censored_fit_flat_signal_is_nan(tc)
            f = 1:0.25:50;
            [ex, off] = compute_CensoredFit(f, [10.^(1 - log10(f)); zeros(size(f))]);
            tc.verifyTrue(isfinite(ex(1)) && isnan(ex(2)) && isnan(off(2)));
        end

        function lambda_curve_matches_lambdacurve(tc)
            R = tc.R;
            for name = {'between', 'within_inside', 'within_outside'}
                nm = name{1};
                args = {'draws', struct('idx', double(R.([nm '_idx'])), 'w', R.([nm '_w']))};
                if ~isempty(R.([nm '_x']))
                    args = [args, {'x', R.([nm '_x']), 'covariates', R.([nm '_cov'])}]; %#ok<AGROW>
                end
                o = ascent_lambda_curve(R.([nm '_sim_la']), R.([nm '_sim_lb']), args{:});
                tol = {'AbsTol', 1e-9};
                tc.verifyEqual(o.s_a, R.([nm '_s_a']), tol{:});
                tc.verifyEqual(o.s_b, R.([nm '_s_b']), tol{:});
                tc.verifyEqual(o.lam_star, R.([nm '_lam_star']), 'RelTol', 1e-9);
                tc.verifyEqual(o.ci, R.([nm '_ci'])(:)', 'RelTol', 1e-9);
                tc.verifyEqual(o.hdi, R.([nm '_hdi'])(:)', 'RelTol', 1e-9);
                tc.verifyEqual(o.p_cross_in_01, R.([nm '_p_cross_in_01']), tol{:});
                tc.verifyEqual(o.s_a_ci, R.([nm '_s_a_ci'])(:)', tol{:});
                tc.verifyEqual(o.s_b_ci, R.([nm '_s_b_ci'])(:)', tol{:});
                tc.verifyEqual(o.lam0, R.([nm '_lam0'])(:)', tol{:});
                tc.verifyEqual(o.lam1, R.([nm '_lam1'])(:)', tol{:});
                tc.verifyEqual(o.lam0_ci90, R.([nm '_lam0_ci90'])(:)', tol{:});
                tc.verifyEqual(o.lam1_ci90, R.([nm '_lam1_ci90'])(:)', tol{:});
                tc.verifyEqual(o.curve, R.([nm '_curve']), tol{:});
                tc.verifyEqual(o.placement, strtrim(R.([nm '_placement'])));
                tc.verifyEqual(o.verdict, strtrim(R.([nm '_verdict'])));
            end
        end

        function lambda_curve_refuses_nonfinite_rows(tc)
            la = [0.1; -0.2; NaN; 0.4; 0.3]; lb = [0.2; 0.1; 0.3; 0.5; 0.1];
            tc.verifyError(@() ascent_lambda_curve(la, lb, 'nboot', 50), 'ascent_lambda_curve:nonfinite');
            o = ascent_lambda_curve(la, lb, 'nboot', 50, 'dropna', true);
            tc.verifyEqual([o.n o.n_dropped], [4 1]);
        end

        function lambda_curve_own_draws_are_reproducible(tc)
            % seeded private stream: same numbers twice, global RNG untouched
            rng(5); g = rng;
            la = (1:20)' / 20; lb = la * 1.5 + sin(1:20)' / 10;
            o1 = ascent_lambda_curve(la, lb, 'nboot', 200, 'seed', 3);
            o2 = ascent_lambda_curve(la, lb, 'nboot', 200, 'seed', 3);
            tc.verifyEqual(o1.ci, o2.ci);
            tc.verifyEqual(rng, g);
            tc.verifyEqual(o1.lam_star, mean(la) / mean(lb), 'RelTol', 1e-12);
            tc.verifyEqual(o1.placement, 'inside');    % lambda* = 2/3 with a tight background change
        end

        function aperiodic_outputs_both_rules(tc)
            EEG = sim_dataset(tc);
            for bg = {'specparam', 'censored'}
                [~, E] = evalc_compute(EEG, 'measure', 'Aperiodic', 'vis', false, 'progress', false, ...
                    'save', 'never', 'parallel', false, 'apbackground', bg{1});
                d = E.ascent.Aperiodic.data;
                tc.verifyEqual(d.alpha_osc, d.alpha_raw - d.alpha_bg, 'RelTol', 1e-10);
                tc.verifyEqual(d.alpha_div, d.alpha_osc ./ d.alpha_bg, 'RelTol', 1e-12);
                tc.verifyEqual(d.alpha_nonpos, mean(d.alpha_osc <= 0));
                tc.verifyEqual(E.ascent.Aperiodic.params.apBackground, bg{1});
                % corrected PSD: division by the background model (lambda = 1)
                tc.verifySize(d.psd_corrected, size(d.psd));
                tc.verifyEqual(size(d.psd, 2), numel(d.freqs));
            end
            % the censored background equals compute_CensoredFit on the same spectra
            [~, E] = evalc_compute(EEG, 'measure', 'Aperiodic', 'vis', false, 'progress', false, ...
                'save', 'never', 'parallel', false, 'apbackground', 'censored', 'freqrange', [1 50]);
            d = E.ascent.Aperiodic.data;
            [ex, off] = compute_CensoredFit(d.freqs, d.psd, 'FitRange', [2 45], 'Censor', [6 16]);
            [~, a] = compute_AperiodicBandPower(d.freqs, d.psd, ex, off, [8 13]);
            tc.verifyEqual(d.alpha_osc, a, 'RelTol', 1e-10);
            tc.verifyEqual(d.bg_exponent, ex, 'RelTol', 1e-12);
        end

        function censored_background_extends_the_psd_range(tc)
            % default PSD range 1-40 Hz: the fit still covers 2-45 Hz, saved PSD stays 1-40
            EEG = sim_dataset(tc);
            [~, E] = evalc_compute(EEG, 'measure', 'Aperiodic', 'vis', false, 'progress', false, ...
                'save', 'never', 'parallel', false, 'apbackground', 'censored', ...
                'bgcensor', [6 25]);
            d = E.ascent.Aperiodic.data; prm = E.ascent.Aperiodic.params;
            tc.verifyEqual(d.freqs([1 end]), [1 40]);
            tc.verifyEqual(prm.bgFitRange, [2 45]);
            tc.verifyEqual(prm.bgCensor, [6 25]);
        end

        function spectral_covariates_follow_the_background(tc)
            EEG = sim_dataset(tc);
            [~, E] = evalc_compute(EEG, 'measure', 'SampEn', 'vis', false, 'progress', false, ...
                'save', 'never', 'parallel', false, 'spectralcovariates', true, 'apbackground', 'censored');
            cv = E.ascent.SampEn.covariates;
            tc.verifyEqual(cv.alpha_div, cv.alpha_osc ./ cv.alpha_bg, 'RelTol', 1e-12);
            tc.verifyEqual(cv.apBackground, 'censored');
        end
    end
end

function EEG = sim_dataset(tc)
% Simulated: 1/f (brown + white) noise on 3 channels, 60 s at 256 Hz, a 10 Hz
% sinusoid added to channel 2. Seeded; test input only.
tc.assumeTrue(~isempty(which('eeg_emptyset')));
fs = 256; n = 60*fs; rng(7);
X = cumsum(randn(3, n), 2); X = X - movmean(X, fs, 2) + 3*randn(3, n);
X(2,:) = X(2,:) + 8*sin(2*pi*10*(0:n-1)/fs);
EEG = eeg_emptyset; EEG.srate = fs; EEG.pnts = n; EEG.nbchan = 3; EEG.trials = 1;
EEG.data = X; EEG.xmin = 0; EEG.xmax = (n-1)/fs; EEG.times = (0:n-1)/fs*1000;
EEG.chanlocs = struct('labels', {'Fz','Cz','Pz'}, 'X', {1 0 -1}, 'Y', {0 0 0}, 'Z', {0 1 0}); EEG.ref = 'average';
end

function [txt, E, com] = evalc_compute(EEG, varargin) %#ok<INUSD>
ws = warning('off', 'all'); c = onCleanup(@() warning(ws)); %#ok<NASGU>
[txt, E, com] = evalc('ascent_compute(EEG, varargin{:})');
end
