classdef test_epoched_data < matlab.unittest.TestCase
% Epochs and boundary events: templates, coarse-graining windows, filters and
% Welch windows stay within one segment, and the counts are pooled over
% segments (Grandy et al. 2016). Checked against brute-force counts, against
% the order of the epochs (pooled values cannot depend on it; joined ones did),
% and through ascent_compute.
%
%   runtests('tests/test_epoched_data.m')
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    properties
        fs = 256
    end

    methods (Test)

        function counts_equal_brute_force(tc)
            rng(1);
            x = filter(1, [1 -.8], randn(1, 1500)); x(700) = NaN;
            br = [300 301 900];                    % includes a 1-sample segment
            for m = 1:3
                for tau = 1:2
                    [f, l] = segment_limits(numel(x), br, isfinite(x));
                    [B, A] = deal([]);
                    for k = 1:numel(f)
                        for i = f(k):l(k)-(m-1)*tau, B = [B; x(i+(0:m-1)*tau)]; end %#ok<AGROW>
                        for i = f(k):l(k)-m*tau,     A = [A; x(i+(0:m)*tau)];   end %#ok<AGROW>
                    end
                    want = [nnz(pdist(A, 'chebychev') <= .3), size(A,1)*(size(A,1)-1)/2, ...
                            nnz(pdist(B, 'chebychev') <= .3), size(B,1)*(size(B,1)-1)/2];
                    for route = {'sweep', 'pairs'}
                        [~, c] = sampen_exact(x, m, .3, tau, route{1}, br);
                        tc.verifyEqual(c, want, sprintf('m %d tau %d %s', m, tau, route{1}));
                    end
                    [~, pm, pm1] = fuzz_engine_raw(x, m, .3, 2, tau, 'exponential', false, [], [], 'global', br);
                    tc.verifyEqual([pm pm1], [mean(exp(-pdist(B,'chebychev').^2/.3)), ...
                        mean(exp(-pdist(A,'chebychev').^2/.3))], 'RelTol', 1e-12);
                end
            end
        end

        function no_breaks_change_nothing(tc)
            rng(2); X = filter(1, [1 -.9], randn(2, 3000), [], 2);
            args = {'Parallel', false, 'Progress', false};
            tc.verifyEqual(compute_SampEn(X, args{:}, 'Breaks', []), compute_SampEn(X, args{:}));
            [cg, b] = coarse_segments(X(1,:), 3, 'mean', 2, []);
            tc.verifyEqual(cg, mean(reshape(X(1, 2:2+floor(2999/3)*3-1), 3, []), 1));
            tc.verifyEmpty(b);
            tc.verifyEqual(segment_bins(3000, 1:5, 2), floor((3000 - 2 + 1) ./ (1:5)));
            tc.verifyEqual(max_scale(3000, 4), floor(3000/4));
        end

        function windows_stay_within_segments(tc)
            x = 1:20;                              % segments 1-7, 8-20
            [cg, b] = coarse_segments(x, 3, 'mean', 1, 8);
            tc.verifyEqual(cg, [2 5 9 12 15 18]);  % 7 is left over: no window crosses 7|8
            tc.verifyEqual(b, 3);
            tc.verifyEqual(segment_bins([7 13], 3), 2 + 4);
        end

        function pooled_values_ignore_epoch_order(tc)
            [X, br] = epochs(tc, 40, 1);
            perm = randperm(RandStream('mt19937ar', 'Seed', 5), 40);
            Xp = reshape(X, 3, 256, 40);
            Xp = reshape(Xp(:,:,perm), 3, []);
            a = {'Parallel', false, 'Progress', false};
            f = {
                @(Y, b) compute_SampEn(Y, a{:}, 'Breaks', b)
                @(Y, b) compute_FuzzEn(Y, a{:}, 'Breaks', b)
                @(Y, b) compute_MSE(Y, a{:}, 'scales', 1:4, 'Breaks', b)
                @(Y, b) compute_MFE(Y, a{:}, 'scales', 1:4, 'Breaks', b)
                @(Y, b) compute_CMFE(Y, a{:}, 'scales', 2:4, 'Breaks', b)
                @(Y, b) compute_RCMFE(Y, a{:}, 'scales', 2:4, 'Breaks', b)
                @(Y, b) compute_mMSE(Y, 'Fs', tc.fs, a{:}, 'scales', 1:4, 'Breaks', b)
                @(Y, b) compute_HigFracDim(Y, a{:}, 'Breaks', b)
                @(Y, b) compute_psd(Y, tc.fs, a{:}, 'winSec', 1, 'Breaks', b)};
            for k = 1:numel(f)
                [~, v1] = evalc('f{k}(X, br)');
                [~, v2] = evalc('f{k}(Xp, br)');
                [~, v0] = evalc('f{k}(Xp, [])');     % joined: the order changes the value
                tc.verifyTrue(all(isfinite(v1), 'all'), func2str(f{k}));
                tc.verifyEqual(v2, v1, 'RelTol', 1e-10, func2str(f{k}));
                tc.verifyGreaterThan(max(abs(v0 - v1), [], 'all'), 1e-6, func2str(f{k}));
            end
        end

        function joins_change_entropy(tc)
            % epochs with a different offset each: joined, every join is a jump
            [X, br] = epochs(tc, 40, 3);
            X = reshape(X, 3, 256, 40) + 3 * randn(RandStream('mt19937ar', 'Seed', 6), 1, 1, 40);
            X = reshape(X, 3, []);
            a = {'Parallel', false, 'Progress', false};
            pooled = compute_SampEn(X, a{:}, 'Breaks', br);
            joined = compute_SampEn(X, a{:});
            tc.verifyTrue(all(isfinite([pooled joined]), 'all'));
            tc.verifyNotEqual(pooled, joined);
        end

        function psd_averages_welch_windows_in_segments(tc)
            rng(3); x = randn(1, 4*256);
            p = compute_psd(x, tc.fs, 'winSec', 1, 'overlap', 0, 'freqRange', [1 40], ...
                'detrend', false, 'Breaks', [257 513 769], 'Parallel', false, 'Progress', false);
            q = compute_psd(x, tc.fs, 'winSec', 1, 'overlap', 0, 'freqRange', [1 40], ...
                'detrend', false, 'Parallel', false, 'Progress', false);
            tc.verifyEqual(p, q, 'RelTol', 1e-10);   % windows at the epoch limits: the same windows
            tc.verifyError(@() compute_psd(x, tc.fs, 'winSec', 2, 'Breaks', [257 513 769], ...
                'Parallel', false, 'Progress', false), 'compute_psd:ShortSegments');
        end

        function ascent_compute_pools_epochs(tc)
            EEG = epoched_dataset(tc, 30);
            [X, br] = deal(EEG.data(:,:), 256 * (1:29) + 1);
            for meas = {'SampEn', 'RCMFE', 'HigFracDim'}
                [txt, E] = evalc_compute(EEG, 'measure', meas{1}, 'vis', false, 'progress', false, ...
                    'save', 'never', 'spectralcovariates', false, 'parallel', false);
                tc.verifySubstring(txt, '30 epochs');
                v = E.ascent.(meas{1}).data;
                switch meas{1}
                    case 'SampEn'
                        tc.verifyEqual(v, compute_SampEn(X, 'Breaks', br, 'Parallel', false, 'Progress', false));
                    case 'HigFracDim'
                        tc.verifyEqual(v, compute_HigFracDim(X, 'Breaks', br, 'RobustFit', 'theilsen', ...
                            'MinScales', 4, 'Parallel', false, 'Progress', false));
                    otherwise
                        tc.verifyTrue(any(isfinite(v), 'all'));
                end
            end
            % the spectral covariates run on the epochs (1-s window) too
            [~, E] = evalc_compute(EEG, 'measure', 'SampEn', 'vis', false, 'progress', false, ...
                'save', 'never', 'spectralcovariates', true, 'winSec', 1, 'parallel', false);
            tc.verifyTrue(all(isfinite(E.ascent.SampEn.covariates.exponent)));
        end

        function aperiodic_on_epochs(tc)
            EEG = epoched_dataset(tc, 30);
            [~, E] = evalc_compute(EEG, 'measure', 'Aperiodic', 'winSec', 1, 'vis', false, ...
                'progress', false, 'save', 'never', 'parallel', false);
            d = E.ascent.Aperiodic.data;
            tc.verifyTrue(all(isfinite(d.exponent)) && all(isfinite(d.offset)));
            p = compute_psd(EEG.data(:,:), 256, 'winSec', 1, 'Breaks', 256 * (1:29) + 1, ...
                'freqRange', E.ascent.Aperiodic.params.freqRange, 'Parallel', false, 'Progress', false);
            tc.verifyEqual(d.psd, p, 'RelTol', 1e-12);
        end
    end
end


function [X, br] = epochs(~, nEp, seed)
% nEp epochs of 1 s at 256 Hz, 3 channels: AR(1) plus a 10-Hz rhythm of random phase per epoch
rs = RandStream('mt19937ar', 'Seed', seed);
t  = (0:255) / 256;
X  = zeros(3, 256, nEp);
for e = 1:nEp
    X(:,:,e) = filter(1, [1 -.8], randn(rs, 3, 256), [], 2) + sin(2*pi*10*t + 2*pi*rand(rs));
end
X  = reshape(X, 3, []);
br = 256 * (1:nEp-1) + 1;
end

function EEG = epoched_dataset(tc, nEp)
tc.assumeTrue(~isempty(which('eeg_emptyset')));
X = epochs(tc, nEp, 4);
EEG = eeg_emptyset; EEG.srate = 256; EEG.pnts = 256; EEG.nbchan = 3; EEG.trials = nEp;
EEG.data = reshape(X, 3, 256, nEp); EEG.xmin = -.2; EEG.xmax = EEG.xmin + 255/256;
EEG.times = (EEG.xmin + (0:255)/256) * 1000;
EEG.chanlocs = struct('labels', {'Fz','Cz','Pz'}, 'X', {1 0 -1}, 'Y', {0 0 0}, 'Z', {0 1 0}); EEG.ref = 'average';
end

function [txt, E, com] = evalc_compute(EEG, varargin) %#ok<INUSD>
ws = warning('off', 'all'); c = onCleanup(@() warning(ws)); %#ok<NASGU>
[txt, E, com] = evalc('ascent_compute(EEG, varargin{:})');
end
