classdef test_higuchi_intervals < matlab.unittest.TestCase
% compute_HigFracDim: default outputs against the v2.2 code, and the explicit
% interval list 'K'.
%
%   runtests('tests/test_higuchi_intervals.m')
%
% Needs the plugin folder and its functions/ on the path. tests/baseline_higuchi.mat
% holds the outputs of the v2.2 code (commit ebecf8c) on the signal X stored in
% tests/baseline_multiscale.mat (info without its params field).
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    properties (TestParameter)
        baseCase = {'default', 'kmax8', 'kmax32_ols', 'minscales20'};
    end

    properties
        X      % 3 x 5120 signal of the multiscale baseline
        Base   % v2.2 outputs
    end

    methods (TestClassSetup)
        function load_baseline(tc)
            here = fileparts(mfilename('fullpath'));
            S = load(fullfile(here, 'baseline_multiscale.mat'), 'X');
            tc.X = S.X;
            tc.Base = load(fullfile(here, 'baseline_higuchi.mat'));
        end
    end

    methods (Test)
        function default_matches_v22(tc, baseCase)
            ref = tc.Base.(baseCase);
            [D, SD, info] = run_hfd(tc.X, ref.args{:});
            tc.verifyTrue(isequaln(D, ref.D), sprintf('D differs, max |diff| %g', max(abs(D - ref.D))));
            tc.verifyTrue(isequaln(SD, ref.SD), sprintf('SD differs, max |diff| %g', max(abs(SD - ref.SD))));
            fn = fieldnames(ref.info);
            for j = 1:numel(fn)
                tc.verifyTrue(isequaln(info.(fn{j}), ref.info.(fn{j})), ['info.' fn{j} ' differs']);
            end
        end

        function full_list_equals_default(tc)
            [D0, SD0, i0] = run_hfd(tc.X, 'Kmax', 16);
            [D1, SD1, i1] = run_hfd(tc.X, 'K', 16:-1:1);   % unsorted
            tc.verifyTrue(isequaln(D1, D0));
            tc.verifyTrue(isequaln(SD1, SD0));
            tc.verifyTrue(isequaln(i1.Lk, i0.Lk));
            tc.verifyEqual(i1.k, 1:16);
        end

        function list_lengths_equal_default_lengths(tc)
            % L(k) at each listed k is the curve length of the 1:Kmax run
            K = [2 3 5 8 13 21 32];
            [~, ~, i0] = run_hfd(tc.X, 'Kmax', 32);
            [~, ~, i1] = run_hfd(tc.X, 'K', K);
            for ch = 1:size(tc.X, 1)
                tc.verifyTrue(isequaln(i1.Lk{ch}, i0.Lk{ch}(K)));
                tc.verifyEqual(i1.logInvk{ch}, log(1 ./ K(:)));
            end
        end

        function list_fit_uses_listed_k(tc)
            % OLS slope of log L(k) on log(1/k) at the listed k, by hand
            K = 2:2:32;
            [D, ~, info] = run_hfd(tc.X, 'K', K, 'RobustFit', 'ols');
            for ch = 1:size(tc.X, 1)
                b = [ones(numel(K), 1), log(1 ./ K(:))] \ log(info.Lk{ch});
                tc.verifyEqual(D(ch), b(2), 'AbsTol', 1e-12);
            end
            tc.verifyEqual(info.k, K);
        end

        function short_list_falls_back_to_ols(tc)
            % fewer listed k than MinScales: OLS through them and the flag set
            [D, ~, info] = run_hfd(tc.X, 'K', [2 4 8]);
            for ch = 1:size(tc.X, 1)
                tc.verifyEqual(info.fitMethod{ch}, 'ols');
                tc.verifyTrue(info.flags{ch}.fewScales);
                b = [ones(3, 1), log(1 ./ [2; 4; 8])] \ log(info.Lk{ch});
                tc.verifyEqual(D(ch), b(2), 'AbsTol', 1e-12);
            end
            [~, ~, info] = run_hfd(tc.X, 'K', [2 4 8 16]);   % MinScales 4 reached
            tc.verifyEqual(info.fitMethod{1}, 'theilsen');
        end

        function too_short_signal_is_nan(tc)
            % N < 2*max(k): NaN with the fewScales flag, as for Kmax
            [D, ~, info] = run_hfd(tc.X(:, 1:63), 'K', [2 32]);
            tc.verifyTrue(all(isnan(D)));
            tc.verifyTrue(info.flags{1}.fewScales);
            D = run_hfd(tc.X(:, 1:64), 'K', [2 32]);
            tc.verifyTrue(all(isfinite(D)));
        end

        function invalid_lists_error(tc)
            bad = {[2 3.5], [0 2], -1, [2 NaN], [2 Inf], [2 3; 4 5], 'abc', true, 2+1i};
            for b = 1:numel(bad)
                tc.verifyError(@() run_hfd(tc.X, 'K', bad{b}), 'MATLAB:InputParser:ArgumentFailedValidation', ...
                    sprintf('accepted K = %s', mat2str(bad{b})));
            end
            tc.verifyError(@() run_hfd(tc.X, 'K', [4 4]), 'compute_HigFracDim:FewIntervals');
        end
    end
end

function [D, SD, info] = run_hfd(X, varargin)
[D, SD, info] = compute_HigFracDim(X, 'Parallel', false, 'Progress', false, varargin{:});
end
