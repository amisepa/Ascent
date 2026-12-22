function out = ascent_lambda_curve(la, lb, varargin)
% ascent_lambda_curve - Does a narrowband power effect depend on how the
% aperiodic (1/f) background is removed?
%
%   out = ascent_lambda_curve(la, lb)                      % within subjects
%   out = ascent_lambda_curve(la, lb, 'x', age, 'covariates', sex)   % between
%
% With a the periodic and b the aperiodic power in a band (e.g. alpha_osc and
% alpha_bg from ascent_compute), periodic power under an assumed coupling
% exponent lambda is
%
%       y = ln a - lambda * ln b
%
% lambda = 0 subtracts the background in linear power (a = T - b, as IRASA's
% oscillatory spectrum), lambda = 1 divides it out (a/b, as specparam's peak
% heights and dB baselines). Any linear effect on y is linear in lambda,
%
%       s(lambda) = s_a - lambda * s_b,
%
% with s_a and s_b the same effect computed on ln a and on ln b, so it changes
% sign at the crossover lambda* = s_a / s_b. A crossover outside [0 1] means the
% direction of the effect does not depend on the rule; one inside [0 1] means
% it does: subtracting and dividing give opposite signs.
%
% Placement (out.placement), from the 90% t intervals of the effect at
% lambda = 0 and at lambda = 1 (out.lam0_ci90, out.lam1_ci90):
%   'inside'        both exclude zero, with opposite signs: the sign depends on
%                   the rule
%   'outside'       both exclude zero, with the same sign: it does not
%   'undetermined'  at least one includes zero
% A wrong placement has a probability of about 5% at most. 'outside' does not
% show that an effect exists: without any effect it still comes out in about
% 5% of data sets. lambda* is large whenever the background barely changes:
% when the interval of s_b includes zero (out.lam_star_bounded false), lambda*
% is unbounded and its intervals are not informative, while the effects at
% lambda = 0 and 1 still are.
%
% INPUTS
%   la, lb  ln a and ln b (natural log), one value per subject. Within
%           subjects: paired differences (condition 2 - condition 1). Between
%           subjects: the values themselves, with the predictor in 'x'.
%           ln a does not exist for a <= 0: rows that are not finite raise an
%           error unless 'dropna' is true, because dropping them selects on the
%           periodic estimate, which grows with the background. Report
%           out.n_dropped with the result.
%
% NAME-VALUE OPTIONS
%   'x'           predictor, one value per subject ([] = within-subject mean
%                 difference). The effect is its least-squares coefficient.
%   'covariates'  [nSubj x k] nuisance covariates (needs 'x')
%   'nboot'       bootstrap draws (default 2000)
%   'seed'        seed of the bootstrap stream (default 0). A private
%                 RandStream: the global random state is not touched.
%   'grid'        lambda values of out.curve (default 0:0.05:1)
%   'dropna'      drop non-finite rows (default false)
%   'level'       level of the end intervals used by the placement (default 0.90)
%   'draws'       struct with idx [n x nboot] row indices and w [n x nboot]
%                 weights summing to 1 per column, to reuse given draws
%
% OUTPUT (struct)
%   n, n_dropped, design ('within' | 'between')
%   s_a, s_b            effect on ln a and on ln b (mean difference or slope)
%   lam_star            crossover s_a / s_b
%   ci                  pairs-bootstrap 95% percentile interval of lam_star
%   hdi                 Bayesian-bootstrap 95% highest-density interval of lam_star
%   p_cross_in_01       share of Bayesian-bootstrap draws with lam_star in [0 1]
%   s_a_ci, s_b_ci      pairs-bootstrap 95% intervals of s_a and s_b
%   lam_star_bounded    false when s_b_ci includes zero
%   lam0, lam1          [estimate lower upper]: effect at lambda = 0 (on ln a)
%                       and lambda = 1 (on ln a - ln b), 95% bootstrap interval
%   lam0_ci90, lam1_ci90  [lower upper] t intervals at 'level' (one-sample, or
%                       HC3 for a slope): the placement uses these
%   placement           'inside' | 'outside' | 'undetermined' (see above)
%   verdict             from the 95% bootstrap intervals: 'holds under both',
%                       'reverses', 'depends on lambda' or 'null under both'
%   grid, curve         lambda values; estimate, lower and upper at each
%   boot, bayes         bootstrap draws of [s_a s_b], nboot x 2
%
% lambda is identified only across spectra whose background varies (subjects,
% conditions, epochs), never from one spectrum or one short window: ASCENT has
% no time-resolved lambda. On independent components a and b share each IC's
% arbitrary scale: within-subject contrasts of the same IC, lambda* and a/b are
% fine, but absolute a is comparable within an IC only.
%
% Same computation as lambdacurve.lambda_curve and lambdacurve.placement
% (Python, github.com/amisepa/oneoverf-separation): with the same draws
% ('draws'), the same numbers to rounding (tests/test_lambda_rules.m).
% Percentiles interpolate as numpy's do. MATLAB's own draws differ from numpy's.
%
% Cannard, C., et al. (in preparation). Narrowband power effects in the brain
%   depend on how broadband power is removed.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

ip = inputParser;
addParameter(ip, 'x', []);
addParameter(ip, 'covariates', []);
addParameter(ip, 'nboot', 2000, @(v) isscalar(v) && v >= 1);
addParameter(ip, 'seed', 0);
addParameter(ip, 'grid', 0:0.05:1);
addParameter(ip, 'dropna', false);
addParameter(ip, 'level', 0.90, @(v) isscalar(v) && v > 0 && v < 1);
addParameter(ip, 'draws', []);
parse(ip, varargin{:});
o = ip.Results;

la = double(la(:)); lb = double(lb(:));
if numel(la) ~= numel(lb), error('ascent_lambda_curve: la and lb must have the same length.'); end
x = o.x; C = o.covariates;
if isempty(x) && ~isempty(C), error('ascent_lambda_curve: covariates need a predictor x.'); end
between = ~isempty(x);
if isvector(C) && numel(C) == numel(la), C = C(:); end
X = ones(numel(la), 1);
if between, X = [X, double(x(:)), double(C)]; end
if size(X, 1) ~= numel(la), error('ascent_lambda_curve: x and covariates need one row per subject.'); end

ok = isfinite(la) & isfinite(lb) & all(isfinite(X), 2);
nDropped = sum(~ok);
if nDropped > 0 && ~o.dropna
    error('ascent_lambda_curve:nonfinite', ['%d of %d rows are not finite (ln a of a <= 0?). ' ...
        'Dropping them selects on the periodic estimate; set ''dropna'', true to drop them ' ...
        'anyway and report n_dropped.'], nDropped, numel(ok));
end
Y = [la(ok) lb(ok)];                     % [n x 2]: ln a, ln b
X = X(ok, :);                            % [n x k]
[n, k] = size(X);
if n < k + 2, error('ascent_lambda_curve: too few complete rows (%d).', n); end

% Point estimates
if between
    c = X \ Y;  s = c(2, :);
else
    s = mean(Y, 1);
end
s_a = s(1); s_b = s(2);

% Pairs bootstrap and Bayesian bootstrap (Dirichlet(1,...,1) weights)
if isempty(o.draws)
    nboot = o.nboot;
    rs = RandStream('twister', 'Seed', o.seed);
    idx = zeros(n, nboot); W = zeros(n, nboot);
    for b = 1:nboot                       % same order as oof_lambda_curve.m
        idx(:, b) = randi(rs, n, n, 1);
        e = -log(rand(rs, n, 1));
        W(:, b) = e / sum(e);
    end
else
    idx = o.draws.idx; W = o.draws.w;
    if size(idx, 1) ~= n || ~isequal(size(W), size(idx))
        error('ascent_lambda_curve: draws must be [n x nboot] with n = %d complete rows.', n);
    end
    nboot = size(idx, 2);
end
if between
    boot = zeros(nboot, 2); bayes = zeros(nboot, 2);
    for b = 1:nboot
        i = idx(:, b);
        c = X(i, :) \ Y(i, :);              boot(b, :)  = c(2, :);
        sw = sqrt(W(:, b));
        c = (X .* sw) \ (Y .* sw);           bayes(b, :) = c(2, :);   % weighted least squares
    end
else
    boot  = [mean(pick(Y(:, 1), idx), 1)', mean(pick(Y(:, 2), idx), 1)'];
    bayes = W' * Y;
end
ls_boot  = boot(:, 1) ./ boot(:, 2);
ls_bayes = bayes(:, 1) ./ bayes(:, 2);

grid_ = double(o.grid(:));
D = boot(:, 1) - boot(:, 2) * grid_';     % [nboot x nGrid] effect at each lambda
curve = [s_a - grid_ * s_b, pct(D, [2.5 97.5])'];

out.n = n;
out.n_dropped = nDropped;
if between, out.design = 'between'; else, out.design = 'within'; end
out.s_a = s_a;
out.s_b = s_b;
if s_b ~= 0, out.lam_star = s_a / s_b; else, out.lam_star = NaN; end
out.ci  = pct(ls_boot(~isnan(ls_boot)), [2.5 97.5])';
out.hdi = hdi(ls_bayes, 0.95);
out.p_cross_in_01 = mean(ls_bayes >= 0 & ls_bayes <= 1);
out.s_a_ci = pct(boot(:, 1), [2.5 97.5])';
out.s_b_ci = pct(boot(:, 2), [2.5 97.5])';
out.lam_star_bounded = out.s_b_ci(1) > 0 || out.s_b_ci(2) < 0;
out.lam0 = [s_a, pct(boot(:, 1), [2.5 97.5])'];
out.lam1 = [s_a - s_b, pct(boot(:, 1) - boot(:, 2), [2.5 97.5])'];
[out.lam0_ci90, out.lam1_ci90] = end_intervals(Y, X, between, o.level);
out.level = o.level;
out.placement = placement(out.lam0_ci90, out.lam1_ci90);
out.verdict = verdict(out.lam0, out.lam1);
out.grid  = grid_;
out.curve = curve;
out.boot  = boot;
out.bayes = bayes;
end

% -------------------------------------------------------------------------
function V = pick(v, idx)
V = v(idx);                               % [n x nboot] resampled column
end

function [ci0, ci1] = end_intervals(Y, X, between, level)
% Two-sided t intervals of the effect on ln a (lambda = 0) and on ln a - ln b
% (lambda = 1): one-sample t within subjects, HC3 standard errors for a slope.
Z = [Y(:, 1), Y(:, 1) - Y(:, 2)];
[n, k] = size(X);
if ~between
    est = mean(Z, 1);
    se  = std(Z, 0, 1) / sqrt(n);
else
    [Q, R] = qr(X, 0);
    B  = R \ (Q' * Z);
    e  = (Z - X * B) ./ (1 - sum(Q.^2, 2));          % HC3 residuals
    H  = R \ Q';
    h  = H(2, :);                                    % row of the coefficient of x
    est = B(2, :);
    se  = sqrt((h.^2) * (e.^2));
end
c = tquantile(0.5 + level / 2, n - k);
ci0 = [est(1) - c * se(1), est(1) + c * se(1)];
ci1 = [est(2) - c * se(2), est(2) + c * se(2)];
end

function t = tquantile(p, nu)
% Quantile p (> 0.5) of Student's t with nu df, without the Statistics Toolbox:
% P(|T| > t) = I_{nu/(nu+t^2)}(nu/2, 1/2).
x = betaincinv(2 * (1 - p), nu / 2, 0.5);
t = sqrt(nu * (1 - x) / x);
end

function v = placement(ci0, ci1)
sig = @(ci) ci(1) > 0 || ci(2) < 0;
if ~(sig(ci0) && sig(ci1))
    v = 'undetermined';
elseif (ci0(1) > 0) == (ci1(1) > 0)
    v = 'outside';
else
    v = 'inside';
end
end

function v = verdict(e0, e1)
sig0 = e0(2) > 0 || e0(3) < 0;
sig1 = e1(2) > 0 || e1(3) < 0;
if sig0 && sig1
    if (e0(2) > 0) == (e1(2) > 0), v = 'holds under both'; else, v = 'reverses'; end
elseif sig0 || sig1
    v = 'depends on lambda';
else
    v = 'null under both';
end
end

function v = pct(x, p)
% Percentiles of each column with linear interpolation between order
% statistics, as numpy.percentile computes them (prctile interpolates
% differently). x: [m x nCol]; v: [numel(p) x nCol].
if isvector(x), x = x(:); end
x = sort(x, 1);
m = size(x, 1);
v = nan(numel(p), size(x, 2));
if m == 0, return; end
for j = 1:numel(p)
    h  = (m - 1) * (p(j) / 100);
    lo = floor(h);
    t  = h - lo;
    a  = x(min(lo, m - 1) + 1, :);
    b  = x(min(lo + 1, m - 1) + 1, :);
    d  = b - a;
    if t >= 0.5, v(j, :) = b - d * (1 - t); else, v(j, :) = a + d * t; end
end
end

function iv = hdi(x, mass)
% Shortest interval containing mass of the finite values of x.
x = sort(x(isfinite(x)));
m = numel(x);
if m < 2, iv = [NaN NaN]; return; end
kk = floor(mass * m);
[~, i] = min(x(kk+1:m) - x(1:m-kk));
iv = [x(i), x(i+kk)];
end
