classdef test_temporal_structure < matlab.unittest.TestCase
% compute_EnvDFA, compute_Irreversibility and compute_Attractor: against independent loop versions,
% signals with known values, and through ascent_compute.
%
%   runtests('tests/test_temporal_structure.m')
%
% Needs the plugin folder and its functions/ on the path (and EEGLAB for the
% ascent_compute tests).
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    properties
        fs = 256
    end

    methods (Test)

        %% ---------- Envelope DFA
        function curve_equals_loop_version(tc)
            % Same envelope, DFA written as nested loops with detrend()
            rng(1); x = cumsum(randn(1, 60*tc.fs)) * .05 + randn(1, 60*tc.fs);
            [e, ~, i] = run_dfa(x, tc.fs, 'Bands', [8 13]);
            env = loop_envelope(x, tc.fs, [8 13]);
            w = round(i.window_s{1} * tc.fs);
            F = arrayfun(@(k) loop_fluctuation(env, k), w);
            tc.verifyEqual(i.F{1}, F, 'RelTol', 1e-9);
            use = i.window_s{1} >= 1.98 & i.window_s{1} <= 6;
            b = polyfit(log10(w(use)), log10(F(use)), 1);
            tc.verifyEqual(e, b(1), 'AbsTol', 1e-9);
        end

        function envelope_equals_hilbert(tc)
            tc.assumeTrue(~isempty(which('fir1')) && ~isempty(which('hilbert')));
            rng(2); x = randn(1, 60*tc.fs); band = [8 13];
            ord = 2 * ceil(tc.fs / band(1));
            y = conv(zscore(x), fir1(ord, band / (tc.fs/2)), 'valid');
            ref = abs(hilbert(y)); ref = ref(tc.fs:end-tc.fs);      % away from hilbert's edges
            env = loop_envelope(x, tc.fs, band); env = env(tc.fs:end-tc.fs);
            c = corrcoef(env, ref);
            tc.verifyGreaterThan(c(1,2), .999);
        end

        function known_exponents(tc)
            % White noise: about .54/.53/.51 (filter memory). A carrier whose log
            % amplitude is fractional noise with H = .85: clearly higher
            rng(3); N = 600 * tc.fs; W = randn(8, N);
            [e, ~, i] = run_dfa(W, tc.fs);
            tc.verifyEqual(mean(e), [.54 .53 .515], 'AbsTol', .03);
            tc.verifyEqual(i.fit_s(2,:), [2 25.1], 'RelTol', .01);   % last grid length below 30 s
            A = exp(.5 * fractional_noise(8, N, .85));
            c = run_dfa(A .* sin(2*pi*10.5*(1:N)/tc.fs), tc.fs, 'Bands', [8 13]);
            tc.verifyEqual(mean(c), .85, 'AbsTol', .06);
        end

        function envelope_cv_of_gaussian_noise(tc)
            rng(4); [~, cv] = run_dfa(randn(4, 300*tc.fs), tc.fs);
            tc.verifyEqual(mean(cv), sqrt(4/pi - 1) * [1 1 1], 'AbsTol', .02);   % Rayleigh: .5227
        end

        function sign_scale_and_offset(tc)
            rng(5); x = randn(2, 150*tc.fs);
            [e, cv, i] = run_dfa(x, tc.fs); [e2, cv2, i2] = run_dfa(-37 * x + 1000, tc.fs);
            tc.verifyEqual(e2, e, 'AbsTol', 1e-9);
            tc.verifyEqual(cv2, cv, 'AbsTol', 1e-9);
            tc.verifyEqual(i2.band_power, 37^2 * i.band_power, 'RelTol', 1e-9);
        end

        function band_power_is_the_power_of_a_sine(tc)
            x = 10 * sin(2*pi*10.5*(1:120*tc.fs)/tc.fs);            % power 50
            [~, ~, i] = run_dfa(x, tc.fs, 'Bands', [8 13]);
            tc.verifyEqual(i.band_power, 50, 'RelTol', .01);
        end

        function missing_samples_are_breaks(tc)
            % A gap must not become a straight line: same result as with a break
            rng(14); x = randn(2, 150*tc.fs); g = 60*tc.fs + (1:10*tc.fs); y = x; y(:, g) = NaN;
            x2 = x(:, [1:g(1)-1 g(end)+1:end]);
            [o1, m1] = run_irr(y, tc.fs); [o2, m2] = run_irr(x2, tc.fs, 'Breaks', g(1));
            tc.verifyEqual([o1 m1], [o2 m2], 'AbsTol', 1e-9);
            tc.verifyLessThan(max(o1(:)), .03);
            e1 = run_dfa(y, tc.fs); e2 = run_dfa(x2, tc.fs, 'Breaks', g(1));
            tc.verifyEqual(e1, e2, 'AbsTol', 1e-3);   % z-scored over different samples: the filter's DC gain
        end

        function low_bands_can_be_fitted(tc)
            rng(15); [e, ~, i] = run_dfa(randn(1, 400*tc.fs), tc.fs, 'Bands', [1 4]);
            tc.verifyTrue(isfinite(e));
            tc.verifyGreaterThanOrEqual(i.fit_s(2), 39);
        end

        function quantized_data_keep_their_irreversibility(tc)
            % After the rank transform of the surrogate test, ties must not
            % become rising ramps: the tested signal stays as reversible as the raw one
            rng(16); x = round(2 * filter(1, [1 -.8], randn(4, 60*tc.fs), [], 2)) / 2;
            [~, si] = compute_surrogates(x, 'N', 1, 'Seed', 0);
            o_raw = run_irr(x, tc.fs); o_tst = run_irr(si.tested, tc.fs);
            tc.verifyLessThan(mean(o_tst(:,1)), 2 * mean(o_raw(:,1)) + .005);
        end

        function epochs_too_short_warn(tc)
            rng(13); x = randn(2, 120*tc.fs);
            [e, ~, i] = tc.verifyWarning(@() run_dfa(x, tc.fs, 'Breaks', 1+2*tc.fs*(1:59)), 'ascent:shortData');
            tc.verifyTrue(all(isnan(e), 'all'));
            tc.verifyTrue(all(isnan(i.fit_s(:))));
        end

        function windows_do_not_cross_breaks(tc)
            % Each segment analysed alone gives the same envelope samples, and the
            % pooled fluctuation is the mean over their windows
            rng(6); x = randn(1, 200*tc.fs); n1 = 120*tc.fs; band = [8 13];
            [~, ~, i] = run_dfa(x, tc.fs, 'Bands', band, 'Breaks', n1+1);
            z = zscore(x); e1 = loop_envelope(z(1:n1), tc.fs, band, false);
            e2 = loop_envelope(z(n1+1:end), tc.fs, band, false); mu = mean([e1 e2]);
            w = round(i.window_s{1}(end-2) * tc.fs);
            [~, r1] = loop_fluctuation(e1, w, mu); [~, r2] = loop_fluctuation(e2, w, mu);
            tc.verifyEqual(i.F{1}(end-2), mean([r1 r2]), 'RelTol', 1e-9);
            tc.verifyEqual(i.n_windows{1}(end-2), numel(r1) + numel(r2));
        end

        function unusable_data(tc)
            rng(7); x = randn(3, 150*tc.fs); x(2,:) = 5; x(3, 100:120) = NaN;
            [e, cv] = run_dfa(x, tc.fs);
            tc.verifyTrue(all(isnan(e(2,:))) && all(isnan(cv(2,:))));
            tc.verifyTrue(all(isfinite(e([1 3],:)), 'all'));
            e = tc.verifyWarning(@() run_dfa(randn(2, 30*tc.fs), tc.fs), 'ascent:shortData');   % 30 s: no theta, no alpha
            tc.verifyTrue(all(isnan(e(:,1:2)), 'all'));
            e = tc.verifyWarning(@() run_dfa(randn(2, 40), tc.fs), 'ascent:shortData');         % shorter than the filter
            tc.verifyTrue(all(isnan(e), 'all'));
            tc.verifyError(@() compute_EnvDFA(x, tc.fs, 'Bands', [100 200]), ?MException);
        end

        %% ---------- Time irreversibility
        function patterns_equal_loop_version(tc)
            rng(8); x = cumsum(randn(1, 3000)); x = x - .98 * [0 x(1:end-1)] + .3 * randn(1, 3000).^2;
            [o, m, i] = run_irr(x, tc.fs);
            for k = 1:3
                [oRef, mRef] = loop_irreversibility(x, i.lags_samples(k));
                tc.verifyEqual(o(k), oRef, 'AbsTol', 1e-12);
                tc.verifyEqual(m(k), mRef, 'RelTol', 1e-9);
            end
            tc.verifyEqual(i.lags_samples, [1 5 10]);
        end

        function known_values(tc)
            y = .4 * ones(1, 15360);
            for k = 2:numel(y), y(k) = 4*y(k-1)*(1-y(k-1)); end
            rng(9); w = randn(1, 15360);
            o = run_irr([y; w], tc.fs, 'Lags', 1000/tc.fs);
            tc.verifyEqual(o(1), .661, 'AbsTol', .01);              % logistic map: irreversible
            tc.verifyLessThan(o(2), .02);                           % white noise: reversible
        end

        function symmetries(tc)
            rng(10); x = filter(1, [1 -.9], randn(1, 8000).^3);
            [o, m] = run_irr(x, tc.fs);
            [oB, mB] = run_irr(fliplr(x), tc.fs);                   % played backwards
            [oS, mS] = run_irr(-5 * x, tc.fs);                      % sign and scale
            oT = run_irr(exp(x / max(abs(x))), tc.fs);              % increasing transform
            tc.verifyEqual([oB; oS; oT], repmat(o, 3, 1), 'AbsTol', 1e-12);
            tc.verifyEqual([mB; mS], repmat(m, 2, 1), 'RelTol', 1e-8);
        end

        function ties_do_not_look_irreversible(tc)
            rng(11); x = round(2 * randn(1, 30000)) / 2;            % many equal neighbours
            tc.verifyLessThan(run_irr(x, tc.fs), .02 * [1 1 1]);
        end

        function patterns_do_not_cross_breaks(tc)
            rng(12); x = randn(1, 4000).^3; n1 = 1500;
            [~, ~, i] = run_irr(x, tc.fs, 'Breaks', n1+1);
            tc.verifyEqual(i.n_patterns, 4000 - 4*i.lags_samples);
            % a sawtooth cut in two: the jump at the cut changes nothing with the break
            s = mod(0:999, 1000); z = [s s+5000];
            [~, m0] = run_irr(s + 0*s, tc.fs, 'Lags', 4); [~, m1] = run_irr(z, tc.fs, 'Lags', 4, 'Breaks', 1001);
            tc.verifyEqual(m1, m0, 'RelTol', 1e-6);
        end

        function lags_are_rounded_with_a_warning(tc)
            tc.verifyWarning(@() compute_Irreversibility(randn(1,500), 100, 'Progress', false), '');
            [~, ~, i] = run_irr(randn(1, 4000), 512);
            tc.verifyEqual(i.lags_samples, [2 10 20]);
        end

        %% ---------- Through ascent_compute
        function ascent_compute_outputs_surrogates_and_history(tc)
            EEG = toy_dataset(tc, 130);
            args = {'vis', false, 'progress', false, 'parallel', false, 'save', 'never', 'spectralcovariates', false};
            [~, E, com] = evalc_compute(EEG, 'measure', 'EnvDFA', 'surrogates', 3, args{:});
            d = E.ascent.EnvDFA;
            tc.verifySize(d.data.exponent, [3 3]); tc.verifySize(d.data.cv, [3 3]);
            tc.verifySize(d.surrogates.exponent.p, [3 3]);
            tc.verifySize(d.surrogates.exponent.values, [3 3 3]);
            ref = run_dfa(EEG.data, EEG.srate);
            tc.verifyEqual(d.data.exponent, ref, 'AbsTol', 1e-12);
            [~, E2] = replay(EEG, com);
            tc.verifyEqual(E2.ascent.EnvDFA.surrogates.exponent.z, d.surrogates.exponent.z);

            [~, E, com] = evalc_compute(EEG, 'measure', 'Irreversibility', 'irrevlags', [8 30], 'surrogates', 3, args{:});
            d = E.ascent.Irreversibility;
            tc.verifySize(d.data.ordinal, [3 2]); tc.verifySize(d.surrogates.moment.z, [3 2]);
            [~, E2] = replay(EEG, com);
            tc.verifyEqual(E2.ascent.Irreversibility.data, d.data);
        end

        function boundaries_reach_the_measure_and_its_surrogates(tc)
            EEG = toy_dataset(tc, 60); cut = 5000;
            EEG.event = struct('type', {'x', 'boundary'}, 'latency', {10, cut + .5});
            args = {'vis', false, 'progress', false, 'save', 'never', 'spectralcovariates', false};
            [~, E] = evalc_compute(EEG, 'measure', 'Irreversibility', 'surrogates', 2, args{:});
            N = EEG.pnts; L = [1 5 10];
            tc.verifyEqual(E.ascent.Irreversibility.info.n_patterns, N - 4*L);
            [~, ref] = evalc('compute_Irreversibility(EEG.data, EEG.srate, ''Breaks'', cut+1)');
            tc.verifyEqual(E.ascent.Irreversibility.data.ordinal, ref, 'AbsTol', 1e-12);
        end

        function no_value_gives_no_p(tc)
            EEG = toy_dataset(tc, 60); EEG.data(2,:) = 0;
            [~, E] = evalc_compute(EEG, 'measure', 'Irreversibility', 'surrogates', 2, 'vis', false, ...
                'progress', false, 'save', 'never', 'spectralcovariates', false);
            p = E.ascent.Irreversibility.surrogates.ordinal.p;
            tc.verifyTrue(all(isnan(p(2,:))) && all(isfinite(p([1 3],:)), 'all'));
        end

        function ic_scalp_map(tc)
            % Weighted average: within the range of the values, unchanged by the
            % sign and scale of the ICs, flat for equal values, NaN ICs left out
            rng(21); A = randn(20, 8); v = .5 + rand(8, 1);
            m = ic_scalp_average(v, A);
            W = abs(A) ./ vecnorm(A); ref = zeros(20, 1);
            for c = 1:20, ref(c) = sum(W(c,:) .* v') / sum(W(c,:)); end
            tc.verifyEqual(m, ref, 'RelTol', 1e-12);
            tc.verifyTrue(all(m >= min(v) & m <= max(v)));
            tc.verifyEqual(ic_scalp_average(v, A .* [-1 3 -.2 1 50 -7 1 .01]), m, 'RelTol', 1e-12);
            tc.verifyEqual(ic_scalp_average(.7 * ones(8,1), A), .7 * ones(20,1));
            v(3) = NaN; k = [1 2 4:8];
            tc.verifyEqual(ic_scalp_average(v, A), ic_scalp_average(v(k), A(:,k)), 'RelTol', 1e-12);
            % One IC alone at a channel gives its value there
            tc.verifyEqual(ic_scalp_average([1; 2; 3], eye(3)), [1; 2; 3]);
            tc.verifyTrue(all(isnan(ic_scalp_average(nan(8,1), A))));
        end

        function ica_domain(tc)
            EEG = toy_dataset(tc, 60);
            EEG.icaweights = eye(3); EEG.icasphere = eye(3); EEG.icawinv = eye(3);
            EEG.icachansind = 1:3; EEG.icaact = -2 * EEG.data;
            args = {'vis', false, 'progress', false, 'save', 'never', 'spectralcovariates', false};
            [~, A] = evalc_compute(EEG, 'measure', 'Irreversibility', args{:});
            [~, B] = evalc_compute(EEG, 'measure', 'Irreversibility', 'domain', 'ica', args{:});
            tc.verifyEqual(B.ascent.Irreversibility.data.ordinal, A.ascent.Irreversibility.data.ordinal, 'AbsTol', 1e-12);
        end

        %% ---------- Attractor (delay embedding)
        function attractor_closed_form(tc)
            % The covariance of x(t), x(t+tau), x(t+2tau) holds r(tau) and r(2tau):
            % the ratio follows from the autocorrelation; sign and scale do not matter
            rng(30); x = filter(1, [1 -1.6 .8], randn(2, 60*tc.fs), [], 2);
            [r, i] = compute_Attractor(x, tc.fs, 'Delays', [4 25], 'Progress', false);
            for c = 1:2
                for k = 1:2
                    L = i.delays_samples(k); m = size(x,2) - 2*L;
                    P = [x(c,1:m); x(c,1+L:m+L); x(c,1+2*L:m+2*L)].';
                    e = eig(cov(P, 1));
                    tc.verifyEqual(r(c,k), sqrt(min(e) / max(e)), 'RelTol', 1e-9);
                end
            end
            tc.verifyEqual(compute_Attractor(-3 * x, tc.fs, 'Progress', false), r, 'RelTol', 1e-9);
            % White noise: round cloud; a slow signal: flat at 4 ms
            w = compute_Attractor(randn(1, 60*tc.fs), tc.fs, 'Progress', false);
            tc.verifyGreaterThan(w, .95);
            s = compute_Attractor(cumsum(randn(1, 60*tc.fs)), tc.fs, 'Progress', false);
            tc.verifyLessThan(s(1), .1);
        end

        function attractor_gaps_are_breaks(tc)
            rng(31); x = randn(1, 60*tc.fs); g = 20*tc.fs + (1:5*tc.fs); y = x; y(g) = NaN;
            [r1, i1] = compute_Attractor(y, tc.fs, 'Progress', false);
            [r2, i2] = compute_Attractor(x([1:g(1)-1 g(end)+1:end]), tc.fs, 'Breaks', g(1), 'Progress', false);
            tc.verifyEqual(r1, r2, 'AbsTol', 1e-12); tc.verifyEqual(i1.n_points, i2.n_points);
            tc.verifyGreaterThan(r1, .95);
        end

        function attractor_through_ascent_compute(tc)
            EEG = toy_dataset(tc, 30);
            [~, E, com] = evalc_compute(EEG, 'measure', 'Attractor', 'attractordelays', [8 20], 'surrogates', 3, ...
                'vis', false, 'progress', false, 'save', 'never', 'spectralcovariates', false);
            d = E.ascent.Attractor;
            tc.verifySize(d.data.ratio, [3 2]); tc.verifySize(d.surrogates.ratio.p, [3 2]);
            tc.verifyTrue(contains(com, 'attractordelays'));
            [~, E2] = replay(EEG, com);
            tc.verifyEqual(E2.ascent.Attractor.data, d.data);
        end

        function attractor_figures(tc)
            EEG = toy_dataset(tc, 30);
            EEG.chanlocs = convertlocs(EEG.chanlocs, 'cart2all');   % polar coordinates for topoplot
            v = get(groot, 'DefaultFigureVisible'); set(groot, 'DefaultFigureVisible', 'off');
            c = onCleanup(@() set(groot, 'DefaultFigureVisible', v));
            before = findall(groot, 'Type', 'figure');
            evalc_compute(EEG, 'measure', 'Attractor', 'vis', true, 'progress', false, 'save', 'never', 'spectralcovariates', false);
            new = setdiff(findall(groot, 'Type', 'figure'), before);
            tc.verifyEqual(numel(new), 3);          % one map per delay and the clouds
            ax = findall(new(strcmp(get(new, 'Name'), 'Attractor (delay embedding)')), 'Type', 'axes');
            tc.verifyNumElements(ax, 12);           % 3 signals x (data, surrogate) x 2 delays
            close(new);
            h = plot_Attractor(randn(4, 20*tc.fs), tc.fs, 'Surrogate', false);
            tc.verifyNumElements(h, 2); close(h);
        end
    end
end


%% Helpers
function [e, cv, i] = run_dfa(x, fs, varargin)
[e, cv, i] = compute_EnvDFA(x, fs, varargin{:}, 'Progress', false);
end

function [o, m, i] = run_irr(x, fs, varargin)
[o, m, i] = compute_Irreversibility(x, fs, varargin{:}, 'Progress', false);
end

function env = loop_envelope(x, fs, band, doZ)
% Envelope from two real filters in quadrature, written out
if nargin < 4 || doZ, x = zscore(x); end
ord = 2 * ceil(fs / band(1)); n = -ord/2:ord/2; hw = diff(band)/2; fc = mean(band);
g = 2*hw/fs * ones(size(n)); k = n ~= 0; g(k) = sin(2*pi*hw*n(k)/fs) ./ (pi*n(k));
g = g .* (.54 + .46*cos(2*pi*n/ord)); g = g / sum(g);
re = conv(x, 2*g.*cos(2*pi*fc*n/fs), 'valid'); im = conv(x, 2*g.*sin(2*pi*fc*n/fs), 'valid');
env = sqrt(re.^2 + im.^2);
end

function [F, r] = loop_fluctuation(env, w, mu)
if nargin < 3, mu = mean(env); end
y = cumsum(env/mu - 1); r = []; s = 1; step = round(w/2);
while s + w - 1 <= numel(y)
    d = detrend(y(s:s+w-1)); r(end+1) = sqrt(mean(d.^2)); s = s + step; %#ok<AGROW>
end
F = mean(r);
end

function [o, m] = loop_irreversibility(x, L)
x = zscore(x); P = zeros(1,6); Q = P; pm = perms(1:3); n = numel(x) - 2*L;
for t = 1:n
    v = x([t t+L t+2*L]); [~, a] = sort(v); [~, b] = sort(fliplr(v));
    P = P + ismember(pm, a, 'rows')'; Q = Q + ismember(pm, b, 'rows')';
end
P = P/n; Q = Q/n; M = (P+Q)/2; k = P > 0; j = Q > 0;
o = sqrt(.5*sum(P(k).*log2(P(k)./M(k))) + .5*sum(Q(j).*log2(Q(j)./M(j))));
d = x(1+L:end) - x(1:end-L); m = abs(mean(d.^3)) / mean(d.^2)^1.5;
end

function X = fractional_noise(nCh, N, H)
% Spectral synthesis of noise with power f^-(2H-1), unit variance
f = (1:floor(N/2)) / N; A = f .^ (-(2*H-1)/2);
Z = (randn(nCh, numel(f)) + 1i*randn(nCh, numel(f))) .* A;
S = zeros(nCh, N); S(:, 2:numel(f)+1) = Z;
X = real(ifft(S, [], 2)); X = X ./ std(X, 0, 2);
end

function EEG = toy_dataset(tc, sec)
tc.assumeTrue(~isempty(which('eeg_emptyset')));
rng(20); EEG = eeg_emptyset; EEG.srate = 256; EEG.pnts = sec*256; EEG.nbchan = 3; EEG.trials = 1;
EEG.data = filter(1, [1 -.9], randn(3, EEG.pnts), [], 2); EEG.xmax = (EEG.pnts-1)/256;
EEG.chanlocs = struct('labels', {'Fz','Cz','Pz'}, 'X', {1 0 -1}, 'Y', {0 0 0}, 'Z', {0 1 0}); EEG.ref = 'average';
end

function [txt, E, com] = evalc_compute(EEG, varargin) %#ok<INUSD>
ws = warning('off', 'all'); c = onCleanup(@() warning(ws)); %#ok<NASGU>
[txt, E, com] = evalc('ascent_compute(EEG, varargin{:})');
end

function [txt, EEG] = replay(EEG, com) %#ok<INUSD>
ws = warning('off', 'all'); c = onCleanup(@() warning(ws)); %#ok<NASGU>
txt = evalc(com);
end
