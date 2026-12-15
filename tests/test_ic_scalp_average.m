classdef test_ic_scalp_average < matlab.unittest.TestCase
% ic_scalp_average: the scalp map of IC values used by the IC topographies.
%
%   runtests('tests/test_ic_scalp_average.m')
%
% Needs the plugin's functions/ on the path.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

    methods (Test)

        function weighted_average(tc)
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

    end
end
