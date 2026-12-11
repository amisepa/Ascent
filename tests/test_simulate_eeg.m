classdef test_simulate_eeg < matlab.unittest.TestCase
% simulate_eeg: the signals are what its help says they are.

    methods (TestClassSetup)
        function addPaths(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'functions')));
        end
    end

    methods (Test)
        function sizes_and_seed(tc)
            X = simulate_eeg('alpha', [128 1024], 10, 'N', 3, 'Seed', 2);
            tc.verifySize(X{1}, [3 1280]); tc.verifySize(X{2}, [3 10240]);
            tc.verifyEqual(simulate_eeg('alpha', 256, 5, 'N', 2, 'Seed', 9), ...
                           simulate_eeg('alpha', 256, 5, 'N', 2, 'Seed', 9));
            tc.verifyNotEqual(simulate_eeg('alpha', 256, 5, 'Seed', 9), simulate_eeg('alpha', 256, 5, 'Seed', 10));
            W = simulate_eeg('white', [256 512], 4, 'N', 2);
            tc.verifySize(W{1}, [2 1024]); tc.verifySize(W{2}, [2 2048]);
            tc.verifyError(@() simulate_eeg('alpha', 4096, 1), ?MException);
        end

        function same_signal_at_every_rate(tc)
            % low-passed below the lowest Nyquist: every rate holds the same signal
            for ty = {'aperiodic', 'alpha', 'rossler'}
                X = simulate_eeg(ty{1}, [128 256 512 1024], 20, 'N', 3, 'Seed', 4, 'Lowpass', 45);
                for k = 2:4
                    Y = resample(X{k}.', 128, size(X{k}, 2) / 20).';
                    e = X{1}(:, 200:end-200) - Y(:, 200:end-200);
                    tc.verifyLessThan(sqrt(mean(e(:).^2)), 1e-3, sprintf('%s at rate %d', ty{1}, k));
                end
            end
        end

        function lowpass_and_floor(tc)
            fs = 1024;
            X = simulate_eeg('aperiodic', fs, 30, 'N', 4, 'Lowpass', 45);
            [P, f] = pwelch(X.', hann(2048), 1024, 2048, fs); P = mean(P, 2);
            tc.verifyLessThan(sum(P(f > 60)) / sum(P), 1e-6, 'power above the low-pass stopband');
            Y = simulate_eeg('aperiodic', fs, 30, 'N', 4, 'Floor', 60);
            [Q, f] = pwelch(Y.', hann(2048), 1024, 2048, fs); Q = mean(Q, 2);
            % flat above the floor frequency: power at 200-400 Hz equal within 20%
            hi = Q(f >= 200 & f <= 400);
            tc.verifyLessThan(std(hi) / mean(hi), .2, 'white floor');
        end

        function spectrum_shape(tc)
            fs = 256;
            X = simulate_eeg('aperiodic', fs, 120, 'N', 8, 'Exponent', 2);
            [P, f] = pwelch(X.', hann(1024), 512, 1024, fs); P = mean(P, 2); k = f >= 2 & f <= 60;
            c = polyfit(log10(f(k)), log10(P(k)), 1);
            tc.verifyEqual(-c(1), 2, 'AbsTol', .05, 'aperiodic exponent');
            A = simulate_eeg('alpha', fs, 120, 'N', 8, 'Exponent', 2, 'PeakFreq', 11, 'PeakHeight', 1);
            [Q, f] = pwelch(A.', hann(1024), 512, 1024, fs); Q = mean(Q, 2);
            % same seed, same random coefficients: the ratio is the peak alone, up to
            % the constant from scaling each signal to unit SD
            ratio = log10(Q ./ P);
            ratio = ratio - median(ratio(f >= 25 & f <= 60));
            [h, i] = max(ratio);
            tc.verifyEqual(f(i), 11, 'AbsTol', .5, 'alpha peak frequency');
            tc.verifyEqual(h, 1, 'AbsTol', .1, 'alpha peak height (log10)');
        end

        function gaussian_vs_nonlinear(tc)
            % linear types are Gaussian; SampEn of the Rossler signal is far below that
            % of surrogates with its spectrum and amplitude distribution, and that of
            % the linear signal is not
            X = simulate_eeg('alpha', 256, 60, 'N', 8, 'Lowpass', 45);
            tc.verifyLessThan(abs(mean(skewness(X, 0, 2))), .1);
            tc.verifyLessThan(abs(mean(kurtosis(X, 0, 2) - 3)), .2);
            z = @(Y) surrogate_z(Y);
            zr = z(simulate_eeg('rossler', 256, 30, 'N', 4, 'NoiseRatio', 0, 'Lowpass', 45));
            zl = z(simulate_eeg('alpha', 256, 30, 'N', 4, 'Lowpass', 45));
            fprintf('surrogate z, Rossler %s, linear %s\n', mat2str(zr', 3), mat2str(zl', 3));
            tc.verifyLessThan(max(zr), -3, 'Rossler below its surrogates');
            tc.verifyLessThan(abs(mean(zl)), 1.5, 'linear signal within its surrogates');
            R = simulate_eeg('rossler', 256, 60, 'N', 8, 'NoiseRatio', 0);
            [P, f] = pwelch(R.', hann(1024), 512, 1024, 256);
            [~, i] = max(mean(P, 2));
            tc.verifyEqual(f(i), 10, 'AbsTol', .75, 'Rossler main frequency');
        end
    end
end

function z = surrogate_z(Y)
% SampEn of each row against 9 'gaussphase' surrogates of it (ends matched)
z = zeros(size(Y, 1), 1);
for c = 1:size(Y, 1)
    y = Y(c, surrogate_segment(Y(c, :)));
    [S, info] = compute_surrogates(y, 'Method', 'gaussphase', 'N', 9, 'Seed', c);
    v0 = compute_SampEn(info.tested, 'Parallel', false, 'Progress', false);
    v  = compute_SampEn(squeeze(S).', 'Parallel', false, 'Progress', false);
    z(c) = (v0 - mean(v)) / std(v);
end
end
