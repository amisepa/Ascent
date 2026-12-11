classdef test_white_noise_theory < matlab.unittest.TestCase
% Measures on signals whose value is known in closed form.
%   SampEn of Gaussian white noise, m = 2, r = .15 SD: -log(erf(r/2)) = 2.4714
%     (a match at m+1 given a match at m is |x - y| <= r for one new pair of
%     independent samples, x - y ~ N(0, 2)).
%   MSE (fixed r, mean coarse-graining) of white noise at scale s: the
%     coarse-grained series is white with variance 1/s, so -log(erf(r*sqrt(s)/2)).
%   mMSE low-pass (r recomputed at each scale): low-pass at Nyquist/s and keep
%     every s-th sample gives white noise again, so -log(erf(r/2)) at every scale.
%   FuzzEn of white noise: -log(E[k(d_m+1)] / E[k(d_m)]) over pairs of
%     independent templates, k the kernel and d the Chebyshev distance (after
%     removing each template's own mean in the local mode). The expectations
%     come from a Monte Carlo over independent pairs, not from compute_FuzzEn;
%     in the global mode they are also 1-D integrals of the Chebyshev CDF
%     erf(t/2)^m. MFE at scale s: the same with samples of SD 1/sqrt(s).
%   Higuchi FD: 2 for white noise; 2 - H for fractional Brownian motion of
%     Hurst exponent H (cumulative sum of exact fractional Gaussian noise,
%     Davies-Harte), since E|B(t+k) - B(t)| = sqrt(2/pi) k^H at every integer k.
%   Aperiodic fit: the exponent of 1/f^b noise is b (up to the Hann window's
%     leakage, computed below from the expected Welch spectrum).
% Tolerances are 4 standard errors: the Monte Carlo SE of the mean over the
% signals, in quadrature with the SE of a Monte Carlo reference where there is
% one. The only allowance left is the one stated at the 1/f + alpha check.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    properties (Constant)
        r = 0.15
        nSig = 8
    end

    methods (TestClassSetup)
        function addPaths(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'functions')));
        end
    end

    methods (Test)
        function sampen_white(tc)
            X = randn(RandStream('mt19937ar', 'Seed', 11), tc.nSig, 20000);
            v = compute_SampEn(X, 'm', 2, 'r', tc.r, 'Parallel', false, 'Progress', false);
            check_mean(tc, v, -log(erf(tc.r / 2)), 0, 'SampEn of white noise');
        end

        function mse_white(tc)
            X = randn(RandStream('mt19937ar', 'Seed', 12), tc.nSig, 20000);
            [v, s] = compute_MSE(X, 'r', tc.r, 'scales', 2:2:10, 'Parallel', false, 'Progress', false);
            for k = 1:numel(s)
                theory = -log(erf(tc.r * sqrt(s(k)) / 2));
                check_mean(tc, v(:, k), theory, 0, sprintf('MSE of white noise, scale %d', s(k)));
            end
        end

        function mmse_lowpass_white(tc)
            % 64 signals of 30000 samples: bias within 1.2 SE (|bias| <= .0012)
            % at every scale, so no allowance for the FIR transition band
            X = randn(RandStream('mt19937ar', 'Seed', 13), tc.nSig, 30000);
            [v, ~, info] = compute_mMSE(X, 'Fs', 256, 'r', tc.r, 'scales', [2 4 8], 'TimeWin', [], ...
                'Parallel', false, 'Progress', false);
            theory = -log(erf(tc.r / 2));
            for k = 1:size(v, 2)
                check_mean(tc, v(:, k), theory, 0, sprintf('low-pass mMSE of white noise, scale %d', info.scales(k)));
            end
        end

        function fuzzen_white(tc)
            % compute_FuzzEn: kernel exp(-d^n / r) or exp(-d^2 / (2 r^2)), d the
            % Chebyshev distance of templates of the z-scored signal; 'local'
            % subtracts each template's mean, 'global' does not
            m = 2; n = 2;
            rs = RandStream('mt19937ar', 'Seed', 17);
            X = randn(rs, 16, 5000);
            for mode = {'local', 'global'}
                for kernel = {'exponential', 'gaussian'}
                    [ref, se] = fuzz_reference(m, tc.r, n, 1, mode{1}, kernel{1}, 4e6, rs);
                    if strcmp(mode{1}, 'global')   % the Monte Carlo against the exact integral
                        exact = fuzz_global_integral(m, tc.r, n, 1, kernel{1});
                        tc.verifyLessThanOrEqual(abs(ref - exact), 4 * se, ...
                            sprintf('Monte Carlo reference, global %s: %.5f vs integral %.5f (SE %.5f)', kernel{1}, ref, exact, se));
                    end
                    v = compute_FuzzEn(X, 'm', m, 'n', n, 'r', tc.r, 'Mode', mode{1}, 'Kernel', kernel{1}, ...
                        'Parallel', false, 'Progress', false);
                    check_mean(tc, v, ref, 0, sprintf('FuzzEn of white noise, %s %s', mode{1}, kernel{1}), se);
                end
            end
        end

        function mfe_white(tc)
            % fixed r and mean coarse-graining: white samples of SD 1/sqrt(s)
            m = 2; n = 2; s = [2 4 8];
            rs = RandStream('mt19937ar', 'Seed', 18);
            X = randn(rs, tc.nSig, 24000);
            for kernel = {'exponential', 'gaussian'}
                [v, sc] = compute_MFE(X, 'r', tc.r, 'scales', s, 'Kernel', kernel{1}, 'Parallel', false, 'Progress', false);
                tc.verifyEqual(sc, s);
                for j = 1:numel(s)
                    [ref, se] = fuzz_reference(m, tc.r, n, 1/sqrt(s(j)), 'local', kernel{1}, 4e6, rs);
                    check_mean(tc, v(:, j), ref, 0, sprintf('MFE of white noise, %s, scale %d', kernel{1}, s(j)), se);
                end
            end
        end

        function davies_harte_covariance(tc)
            % the generator: autocovariance of the noise (zero mean known, so
            % unbiased) and variance of the k-step increments of its sum
            rs = RandStream('mt19937ar', 'Seed', 19);
            lags = 0:5; steps = [1 4 16 64];
            for H = [0.3 0.5 0.7]
                X = fgn(4096, H, 400, rs);
                g = 0.5 * ((lags+1).^(2*H) - 2*lags.^(2*H) + abs(lags-1).^(2*H));
                for i = 1:numel(lags)
                    c = mean(X(:, 1:end-lags(i)) .* X(:, 1+lags(i):end), 2);
                    check_mean(tc, c, g(i), 0, sprintf('fGn autocovariance, H %.1f, lag %d', H, lags(i)));
                end
                B = cumsum(X, 2);
                for i = 1:numel(steps)
                    v = mean((B(:, 1+steps(i):end) - B(:, 1:end-steps(i))).^2, 2);
                    check_mean(tc, v, steps(i)^(2*H), 0, sprintf('fBm increment variance, H %.1f, k %d', H, steps(i)));
                end
            end
        end

        function higuchi_white(tc)
            % 64 signals of 10000 samples: |bias| <= .0004 (within 1.5 SE) at
            % kmax 8, 16 and 32. 32 signals here: the SE of 8 is too uncertain
            % for a tolerance of a few thousandths.
            W = randn(RandStream('mt19937ar', 'Seed', 14), 32, 10000);
            for kmax = [8 16 32]
                fw = compute_HigFracDim(W, 'Kmax', kmax, 'Parallel', false, 'Progress', false);
                check_mean(tc, fw, 2, 0, sprintf('Higuchi FD of white noise, kmax %d', kmax));
            end
        end

        function higuchi_fbm(tc)
            % FD = 2 - H. Higuchi's estimator has a small positive bias that
            % grows with H and kmax and falls with N (log of a mean curve
            % length). Over 2000 signals per case: at N = 2048, +.0042 (SE
            % .0009) for H .7 and kmax 32; at N = 8192, at most +.0012 (SE
            % .0005), against 4 SE >= .009 here.
            rs = RandStream('mt19937ar', 'Seed', 20);
            for H = [0.3 0.5 0.7]
                B = cumsum(fgn(8192, H, 16, rs), 2);
                for kmax = [8 16 32]
                    d = compute_HigFracDim(B, 'Kmax', kmax, 'Parallel', false, 'Progress', false);
                    check_mean(tc, d, 2 - H, 0, sprintf('Higuchi FD of fBm, H %.1f, kmax %d', H, kmax));
                end
                % the power law holds at any k: k = 2, 4, ..., 32 (the durations
                % of k = 1..16 at half the rate) gives the same FD
                d = compute_HigFracDim(B, 'K', 2:2:32, 'Parallel', false, 'Progress', false);
                check_mean(tc, d, 2 - H, 0, sprintf('Higuchi FD of fBm, H %.1f, k = 2:2:32', H));
            end
        end

        function aperiodic_exponent_exact(tc)
            % No peak, 2-40 Hz, no Gaussians: the fit is OLS on log10 power, so
            % its mean is the exponent of the expected Welch spectrum (the true
            % 1/f^1.5 spectrum smoothed by the 4-s Hann window: 1.5014)
            fs = 256;
            X = simulate_eeg('aperiodic', fs, 60, 'N', 32, 'Seed', 16, 'Exponent', 1.5);
            [psd, f] = compute_psd(X, fs, 'freqRange', [1 40], 'winSec', 4, 'overlap', .5, ...
                'window', 'hann', 'detrend', true, 'Parallel', false, 'Progress', false);
            ex = compute_AperiodicFit(f, psd, 'FreqRange', [2 40], 'MaxPeaks', 0, 'Parallel', false, 'Progress', false);
            expected = welch_expected_exponent(fs, 4, 1.5, .5, [2 40]);
            tc.verifyLessThan(abs(expected - 1.5), .002, sprintf('Hann leakage %.4f', expected - 1.5));
            check_mean(tc, ex, expected, 0, 'aperiodic exponent of 1/f^1.5, 2-40 Hz, no peaks fitted');
        end

        function aperiodic_exponent_alpha(tc)
            % 1/f^1.5 + alpha, 1-40 Hz, default specparam. Over 192 signals the
            % mean is 1.514 (SE .003): the Hann window's leakage adds .004 at
            % 1-40 Hz (expected Welch spectrum, peak included), and the peak
            % search fits about 2.9 Gaussians per spectrum to noise bumps,
            % which adds .01 (on 1/f^1.5 noise without alpha the default fit
            % gives 1.511, MaxPeaks 0 gives 1.502, 192 signals). Allowance .02:
            % that bias plus 2 SE of its measurement.
            fs = 256;
            X = simulate_eeg('alpha', fs, 60, 'N', 32, 'Seed', 16, 'Exponent', 1.5);
            [psd, f] = compute_psd(X, fs, 'freqRange', [1 40], 'winSec', 4, 'overlap', .5, ...
                'window', 'hann', 'detrend', true, 'Parallel', false, 'Progress', false);
            [ex, ~] = compute_AperiodicFit(f, psd, 'FreqRange', [1 40], 'Parallel', false, 'Progress', false);
            check_mean(tc, ex, 1.5, .02, 'aperiodic exponent of 1/f^1.5 + alpha, 1-40 Hz');
        end
    end
end

% ========================================================================
function check_mean(tc, v, theory, allowance, what, refSE)
% Mean over the signals within 4 SE (and the reference's SE, if any) of theory
if nargin < 6, refSE = 0; end
v = v(:);
tc.verifyTrue(all(isfinite(v)), [what ': non-finite values']);
se  = sqrt(var(v) / numel(v) + refSE^2);
tol = 4 * se + allowance;
tc.verifyLessThanOrEqual(abs(mean(v) - theory), tol, ...
    sprintf('%s: mean %.4f, theory %.4f, tolerance %.4f (4 SE %.4f + %.4f)', what, mean(v), theory, tol, 4*se, allowance));
fprintf('%-50s mean %.4f  theory %.4f  |diff| %.4f  tol %.4f\n', what, mean(v), theory, abs(mean(v) - theory), tol);
end

function X = fgn(n, H, nSig, rs)
% Fractional Gaussian noise, unit variance, exact covariance
% .5(|k+1|^2H - 2|k|^2H + |k-1|^2H): circulant embedding of size 2n (Davies &
% Harte 1987). One complex draw gives two independent signals. Rows are signals.
k   = (0:n).';
g   = 0.5 * ((k+1).^(2*H) - 2*k.^(2*H) + abs(k-1).^(2*H));
lam = real(fft([g; g(end-1:-1:2)]));             % eigenvalues of the embedding
assert(min(lam) > -1e-10 * max(lam), 'circulant embedding not nonnegative');
lam = max(lam, 0);
M   = 2*n;
nP  = ceil(nSig/2);
W   = fft(sqrt(lam / M) .* complex(randn(rs, M, nP), randn(rs, M, nP)));
Y   = [real(W(1:n, :)), imag(W(1:n, :))];
X   = Y(:, 1:nSig).';
end

function [ref, se] = fuzz_reference(m, r, n, sigma, mode, kernel, nPairs, rs)
% -log(E[k(d_m+1)] / E[k(d_m)]) for pairs of independent templates of iid
% N(0, sigma^2) samples, by Monte Carlo; se by the delta method
D = sigma * (randn(rs, nPairs, m+1) - randn(rs, nPairs, m+1));   % template difference
Dm = D(:, 1:m);
if strcmp(mode, 'local')                         % each template minus its own mean
    Dm = Dm - mean(Dm, 2);
    D  = D  - mean(D, 2);
end
km  = fuzz_kernel(max(abs(Dm), [], 2), r, n, kernel);
km1 = fuzz_kernel(max(abs(D),  [], 2), r, n, kernel);
Em = mean(km); Em1 = mean(km1);
ref = log(Em / Em1);
C  = cov(km, km1);
se = sqrt(C(1,1)/Em^2 + C(2,2)/Em1^2 - 2*C(1,2)/(Em*Em1)) / sqrt(nPairs);
end

function k = fuzz_kernel(d, r, n, kernel)
switch kernel
    case 'exponential', k = exp(-d.^n / r);
    case 'gaussian',    k = exp(-d.^2 / (2*r^2));
end
end

function v = fuzz_global_integral(m, r, n, sigma, kernel)
% Global mode: d is the largest of dim independent |N(0, 2 sigma^2)|, with CDF
% erf(t/(2 sigma))^dim, so E[k(d)] = int -k'(t) erf(t/(2 sigma))^dim dt
switch kernel
    case 'exponential', dk = @(t) (n * t.^(n-1) / r) .* exp(-t.^n / r);
    case 'gaussian',    dk = @(t) (t / r^2) .* exp(-t.^2 / (2*r^2));
end
E = @(dim) integral(@(t) dk(t) .* erf(t / (2*sigma)).^dim, 0, Inf, 'AbsTol', 1e-14, 'RelTol', 1e-12);
v = log(E(m) / E(m+1));
end

function ex = welch_expected_exponent(fs, winSec, b, flatBelow, band)
% Exponent fitted (OLS on log10, as compute_AperiodicFit without peaks) to the
% expected Welch spectrum: the true spectrum max(f, flatBelow)^-b convolved
% with the squared magnitude of the Hann window's transform
L  = winSec * fs; up = 64; Nf = L * up;
nu = (0:Nf-1).' * fs / Nf;
nu(nu > fs/2) = nu(nu > fs/2) - fs;
P  = max(abs(nu), flatBelow) .^ -b;
Pe = real(ifft(fft(P) .* fft(abs(fft(hann(L), Nf)).^2)));   % circular convolution
f  = (0:L/2).' * fs / L;
Pb = Pe(1 + (0:L/2) * up);
mk = f >= band(1) & f <= band(2);
beta = [ones(nnz(mk), 1), log10(f(mk))] \ log10(Pb(mk));
ex = -beta(2);
end
