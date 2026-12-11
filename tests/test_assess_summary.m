classdef test_assess_summary < matlab.unittest.TestCase
% assess_rate_and_length('summary') on result files with known values

    methods (TestClassSetup)
        function addPaths(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
        end
    end

    methods (Test)
        function rate_length_real(tc)
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            rs = RandStream('mt19937ar', 'Seed', 1);
            N = 32; base = randn(rs, N, 1) + 2;
            % yardstick (real EEG, 20 subjects x 2 channels): SD .5 for A; [1 2 4] for B
            % at scales 2:4; for C, SD 1 at scale 21 and 3 at scale 22
            nS = 20; nC = 2;
            ja = job('real', 'yardstick', 256, 'samples', 60, repelem((1:nS)', nC), nC, true, nS, 0);
            sd1 = @(y) std(y(1:nC:end, :));
            yA = repelem(randn(rs, nS, 1), nC); yA = (yA - mean(yA)) ./ sd1(yA) * .5;
            save_res(d, ja, 'A', struct('value', yA), [], '');
            yB = repelem(randn(rs, nS, 3), nC, 1); yB = (yB - mean(yB)) ./ sd1(yB) .* [1 2 4];
            save_res(d, ja, 'B', struct('value', yB), 2:4, '');
            yC = repelem(randn(rs, nS, 2), nC, 1); yC = (yC - mean(yC)) ./ sd1(yC) .* [1 3];
            save_res(d, ja, 'C', struct('value', yC), [21 22], '');

            % rate
            j256 = job('rate', 'p', 256, 'samples', 30, (1:N)', 1, false, N, 5);
            j512 = job('rate', 'p', 512, 'samples', 30, (1:N)', 1, false, N, 5);
            jt   = job('rate', 'p', 512, 'time', 30, (1:N)', 1, false, N, 5);
            jt250 = job('rate', 'p', 250, 'time', 30, (1:N)', 1, false, N, 5);
            % A at 512 Hz = 256 Hz + .1 exactly
            save_res(d, j256, 'A', struct('value', base), [], '');
            save_res(d, j512, 'A', struct('value', base + .1), [], '');
            % B 'time' at 512 Hz (scales 4, 6, 8 = 2, 3, 4 at 256 Hz) = reference + [0 .05 .1]
            Bref = base + [0 1 2];
            save_res(d, j256, 'B', struct('value', Bref), 2:4, '');
            save_res(d, jt,   'B', struct('value', Bref + [0 .05 .1]), [4 6 8], '');
            % C 'time' at 250 Hz: 256-Hz scales 21 and 22 both round to 21 samples
            Cref = base + [0 1];
            save_res(d, j256, 'C', struct('value', Cref), [21 22], '');
            save_res(d, jt250, 'C', struct('value', base + .3), 21, '');
            % D fails at 512 Hz
            save_res(d, j256, 'D', struct('value', base), [], '');
            save_res(d, j512, 'D', struct(), [], 'some error');

            % length at 256 Hz: K = 4 segments per signal, 16 reference signals
            K = 4; rows = repelem((1:N)', K); nR = 16;
            ref = 3 + .05 * randn(rs, nR, 3);            % reference values per scale, small spread
            jr = job('length', 'p', 256, 'samples', 180, (1:nR)', 1, true, nR, 1000);
            save_res(d, jr, 'B', struct('value', ref), 2:4, '');
            mu = mean(ref);
            j10 = job('length', 'p', 256, 'samples', 10, rows, K, false, N, 0);
            x10 = repmat(mu - .2, N*K, 1);              % every segment off by -.2 exactly
            save_res(d, j10, 'B', struct('value', x10), 2:4, '');
            j20 = job('length', 'p', 256, 'samples', 20, rows, K, false, N, 0);
            x20 = repmat(mu, N*K, 1) + .01 * randn(rs, N*K, 3); x20(7, 2) = NaN;
            save_res(d, j20, 'B', struct('value', x20), 2:4, '');
            j5 = job('length', 'p', 256, 'samples', 5, rows, K, false, N, 0);
            save_res(d, j5, 'B', struct('value', repmat(mu(1:2), N*K, 1)), 2:3, '');
            % length at 512 Hz 'time': scales 4, 6, 8 there are 2, 3, 4 at 256 Hz
            jr5 = job('length', 'q', 512, 'time', 60, (1:nR)', 1, true, nR, 1000);
            save_res(d, jr5, 'B', struct('value', ref), [4 6 8], '');
            j5t = job('length', 'q', 512, 'time', 10, rows, K, false, N, 0);
            save_res(d, j5t, 'B', struct('value', x20), [4 6 8], '');

            % real split-half: 2 channels, half 2 = half 1 + noise
            h1 = job('real', 'half1', 256, 'samples', 10, repelem((1:nS)', nC), nC, false, nS, 0);
            h2 = job('real', 'half2', 256, 'samples', 10, repelem((1:nS)', nC), nC, false, nS, 0);
            a = repelem(randn(rs, nS, 1), nC) + .3 * randn(rs, nS*nC, 1);
            b = a + .4 * randn(rs, nS*nC, 1) + .1;
            save_res(d, h1, 'A', struct('value', a), [], '');
            save_res(d, h2, 'A', struct('value', b), [], '');
            % E (two fields) fails at 512 Hz; F fails in both halves
            save_res(d, j256, 'E', struct('a', base, 'b', base), [], '');
            save_res(d, j512, 'E', struct(), [], 'some error');
            save_res(d, h1, 'F', struct(), [], 'too short');
            save_res(d, h2, 'F', struct(), [], 'too short');

            evalc('assess_rate_and_length(''summary'', ''OutDir'', d, ''CheckCode'', false);');
            T = readtable(fullfile(d, 'summary.csv'), 'TextType', 'string');
            L = readtable(fullfile(d, 'min_length.csv'), 'TextType', 'string');

            % ---- rate
            r = T(T.part == "rate" & T.measure == "A" & T.fs == 512, :);
            tc.verifyEqual(r.bias, .1, 'AbsTol', 1e-12);
            tc.verifyEqual([r.bias_lo r.bias_hi], [.1 .1], 'AbsTol', 1e-12);   % no spread
            tc.verifyEqual(r.yard_sd, .5, 'AbsTol', 1e-12);
            tc.verifyEqual(r.bias_sd, .2, 'AbsTol', 1e-12);
            tc.verifyFalse(logical(r.pass));                                  % .2 SD > .1 SD
            r = T(T.part == "rate" & T.measure == "B" & T.params == "time", :);
            tc.verifyEqual(r.scale_ref', [2 3 4]);
            tc.verifyEqual(r.bias', [0 .05 .1], 'AbsTol', 1e-12);
            tc.verifyEqual(r.yard_sd', [1 2 4], 'AbsTol', 1e-12);
            tc.verifyEqual(logical(r.pass'), [true true true]);              % .05/2, .1/4 < .1 SD
            r = T(T.part == "rate" & T.measure == "C" & T.fs == 250, :);       % merged scales
            tc.verifyEqual(r.scale_ref', [21 22]);
            tc.verifyFalse(any(logical(r.failed)));
            tc.verifyEqual(r.bias', [.3 -.7], 'AbsTol', 1e-12);
            tc.verifyEqual(r.yard_sd', [1 3], 'AbsTol', 1e-12);
            r = T(T.part == "rate" & T.measure == "D" & T.fs == 512, :);
            tc.verifyEqual(height(r), 1);
            tc.verifyTrue(logical(r.failed)); tc.verifyEqual(r.pct_undefined, 100);
            r = T(T.part == "rate" & T.measure == "E" & T.fs == 512, :);        % a failed row per field
            tc.verifyEqual(sort(r.field)', ["a" "b"]);
            tc.verifyTrue(all(logical(r.failed)));

            % ---- length: Welch CI with the reference's spread, joint bootstrap
            l = T(T.part == "length" & T.signal == "p" & T.dur == 10, :);
            tc.verifyEqual(l.bias', [-.2 -.2 -.2], 'AbsTol', 1e-12);
            tc.verifyEqual(l.rmse', [.2 .2 .2], 'AbsTol', 1e-12);
            for c = 1:3
                se = std(ref(:, c)) / sqrt(nR);                               % the units have no spread
                h = tinv(.975, nR - 1) * se;                                  % Welch df = nR - 1 here
                tc.verifyEqual([l.bias_lo(c) l.bias_hi(c)], -.2 + [-h h], 'AbsTol', 1e-12);
                tc.verifyGreaterThan(l.rmse_hi(c), .2);                       % reference uncertainty
                tc.verifyLessThan(l.rmse_hi(c), .2 + 2 * h);
            end
            l = T(T.part == "length" & T.signal == "p" & T.dur == 20, :);
            tc.verifyEqual(l.pct_undefined', [0 100/(N*K) 0], 'AbsTol', 1e-12);
            xu = squeeze(mean(reshape(x20(:, 1), K, N), 1, 'omitnan'))';     % scale 2, per signal
            a1 = var(xu) / N; c1 = var(ref(:, 1)) / nR;
            df = (a1 + c1)^2 / (a1^2 / (N - 1) + c1^2 / (nR - 1));
            h = tinv(.975, df) * sqrt(a1 + c1);
            tc.verifyEqual([l.bias_lo(1) l.bias_hi(1)], mean(xu) - mu(1) + [-h h], 'AbsTol', 1e-12);
            tc.verifyEqual(logical(l.pass'), [true false true]);
            l = T(T.part == "length" & T.signal == "p" & T.dur == 5, :);
            tc.verifyEqual(l.scale_ref', [2 3 4]);
            tc.verifyEqual(logical(l.failed'), [false false true]);
            l = T(T.part == "length" & T.signal == "q", :);                  % 512-Hz 'time' arm
            tc.verifyEqual(l.scale_ref', [2 3 4]);
            tc.verifyEqual(l.yard_sd', [1 2 4], 'AbsTol', 1e-12);
            m = L(L.measure == "B" & L.signal == "p", :);
            % scale 2 passes at 5 and 20 but not 10 -> from 20; scale 3 fails at 20 (undefined value)
            tc.verifyEqual(m.minDur(m.scale_ref == 2), 20);
            tc.verifyTrue(isnan(m.minDur(m.scale_ref == 3)));

            % ---- real: ICC(A,1) per channel, averaged, against MATLAB's anova2 mean squares
            f = T(T.part == "real" & T.signal == "split-half" & T.measure == "F", :);
            tc.verifyEqual(height(f), 1); tc.verifyTrue(logical(f.failed));
            e = T(T.part == "real" & T.signal == "split-half" & T.measure == "A", :);
            ref = 0;
            for c = 1:nC
                Z = [a(c:nC:end) b(c:nC:end)];
                [~, tb] = anova2(Z, 1, 'off');
                msc = tb{2, 4}; msr = tb{3, 4}; mse = tb{4, 4}; n = nS; k = 2;
                ref = ref + (msr - mse) / (msr + (k-1)*mse + k*(msc - mse)/n) / nC;
            end
            tc.verifyEqual(e.icc, ref, 'AbsTol', 1e-10);
            tc.verifyTrue(e.icc_lo < e.icc && e.icc < e.icc_hi);
            tc.verifyEqual(logical(e.pass), e.icc_lo >= .75);
        end

        function stale_files_left_out(tc)
            % a file without the current code checksum is not used
            d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            j = job('rate', 'p', 256, 'samples', 30, (1:4)', 1, false, 4, 5);
            save_res(d, j, 'A', struct('value', (1:4)'), [], '');
            msg = '';
            try
                evalc('assess_rate_and_length(''summary'', ''OutDir'', d);');
            catch err
                msg = err.message;
            end
            tc.verifySubstring(msg, 'no usable result files');
        end
    end
end

function j = job(part, proc, fs, conv, dur, rows, K, isRef, N, seed)
j = struct('part', part, 'proc', proc, 'procArgs', {{}}, 'seed', seed, 'N', N, 'fs', fs, 'dur', dur, ...
    'conv', conv, 'rows', rows, 'K', K, 'isRef', isRef);
end

function save_res(d, job, label, v, scales, err)
warn = {}; sig = struct('code', 'test'); seconds = 0; rows = job.rows; %#ok<NASGU>
name = sprintf('%s_%s_%dHz_%s_%gs__%s.mat', job.part, job.proc, job.fs, job.conv, job.dur, label);
save(fullfile(d, name), 'v', 'scales', 'err', 'warn', 'sig', 'seconds', 'rows', 'job');
end
