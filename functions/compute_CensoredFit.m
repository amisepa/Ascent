function [exponent, offset, info] = compute_CensoredFit(freqs, psd, varargin)
% Censored power-law background: one straight line in log-log coordinates,
% fitted with a fixed frequency window left out of every spectrum.
%
%   [exponent, offset, info] = compute_CensoredFit(freqs, psd)
%   [exponent, offset, info] = compute_CensoredFit(freqs, psd, ...
%       'FitRange', [2 45], 'Censor', [6 16])
%
% The background L(f) = 10^offset / f^exponent is fitted over FitRange with
% the Censor window(s) left out, the same window for every spectrum, so the
% number and identity of the fitted bins never vary between channels,
% conditions or participants (Kalamala et al., 2026). Leave out a wide window
% around the alpha peak (6-16 Hz) and, as a check, its harmonic too (6-25 Hz):
% peak or harmonic power that leaks into the fit makes the background follow
% the peak.
%
% The line is fitted by Whittle deviance, sum(log L + P./L), the Gamma
% log-likelihood of a Welch estimate up to a constant. Least squares on log
% power instead sits below the mean power, and the periodic part a = T - b
% then grows with the background. For a power law the deviance is minimized
% over the offset in closed form (10^offset = mean(P .* f.^exponent)), which
% leaves a convex function of the exponent alone, minimized with fminbnd over
% [0.05 6]. Same model, range and bounds as lambdacurve.band_power (Python,
% github.com/amisepa/oneoverf-separation), and the same numbers to rounding.
%
% The exponent and offset are in specparam's fixed-mode convention (offset in
% log10 power, exponent positive), so compute_AperiodicBandPower takes them
% unchanged and stays the one place where the model is evaluated:
%   [T, a, L] = compute_AperiodicBandPower(freqs, psd, exponent, offset, band)
% gives total band power T, a = T - b (lambda = 0) and the model L; b = T - a.
% Report aperiodic parameters from specparam (compute_AperiodicFit); use this
% fit for the background under a narrowband power.
%
% Inputs
%   freqs : [1 x nFreqs] Hz
%   psd   : [nSig x nFreqs] linear power (uV^2/Hz, not log)
% Name-value
%   'FitRange' : [fMin fMax] Hz (default [2 45]); clipped to the frequencies
%                available, with a warning
%   'Censor'   : [lo hi] window(s) left out, one row each (default [6 16]);
%                [] for none
% Outputs
%   exponent, offset : [nSig x 1]; NaN for a signal without positive power
%   info : .dev (Whittle deviance per signal), .nFit (bins fitted), .fitRange,
%          .censor, .model
%
% Power at or below 0, or NaN, is set to 1e-12 before fitting, as in
% lambdacurve.
%
% References:
%   Kalamala, P., Clements, G. M., Gyurkovics, M., et al. (2026). Psychophysiology,
%     63, e70272 (censored regression of the aperiodic component).
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

ip = inputParser;
addParameter(ip, 'FitRange', [2 45], @(x) isnumeric(x) && numel(x) == 2 && x(1) < x(2));
addParameter(ip, 'Censor',   [6 16], @(x) isnumeric(x) && (isempty(x) || size(x, 2) == 2));
parse(ip, varargin{:});
fitRange = double(ip.Results.FitRange(:)');
censor   = double(ip.Results.Censor);

freqs = double(freqs(:)');
if size(psd, 2) ~= numel(freqs)
    error('compute_CensoredFit: psd has %d frequency bins but freqs has %d.', size(psd, 2), numel(freqs));
end
fAvail = freqs(freqs > 0);
if isempty(fAvail), error('compute_CensoredFit: no positive frequencies.'); end
if fitRange(1) < fAvail(1) - 1e-9 || fitRange(2) > fAvail(end) + 1e-9
    clipped = [max(fitRange(1), fAvail(1)), min(fitRange(2), fAvail(end))];
    warning('compute_CensoredFit:FitRange', ['Fit range [%g %g] Hz is beyond the spectrum ' ...
        '([%g %g] Hz): fitting [%g %g] Hz.'], fitRange, fAvail(1), fAvail(end), clipped);
    fitRange = clipped;
end

keep = freqs >= fitRange(1) & freqs <= fitRange(2) & freqs > 0;
for k = 1:size(censor, 1)
    keep = keep & ~(freqs >= censor(k, 1) & freqs <= censor(k, 2));
end
nFit = sum(keep);
if nFit < 3
    error('compute_CensoredFit: only %d bins left to fit in [%g %g] Hz.', nFit, fitRange);
end

logf = log(freqs(keep));                          % [1 x nFit], natural log
P = double(psd(:, keep));                         % [nSig x nFit]
noPower = ~any(P > 0, 2);                         % flat or empty signal: no fit
P(isnan(P)) = 1e-12;                              % as lambdacurve.band_power
P = max(P, 1e-12);
logP = log(P);
sumLogf = sum(logf);

nSig = size(psd, 1);
exponent = nan(nSig, 1);
lnA      = nan(nSig, 1);
dev      = nan(nSig, 1);
opts = optimset('TolX', 1e-12, 'Display', 'off');
for s = find(~noPower)'
    lp = logP(s, :);
    % Profile deviance in the exponent chi (offset solved in closed form):
    %   dev(chi) = n*log(mean(P.*f.^chi)) - chi*sum(log f) + n
    devFun = @(chi) nFit * lmean(lp + chi * logf) - chi * sumLogf + nFit;
    [chi, d] = fminbnd(devFun, 0.05, 6, opts);
    exponent(s) = chi;
    lnA(s) = lmean(lp + chi * logf);              % ln of 10^offset
    dev(s) = d;
end
offset = lnA / log(10);

info = struct('dev', dev, 'nFit', nFit, 'fitRange', fitRange, 'censor', censor, ...
              'model', 'power law, Whittle deviance');
end

function y = lmean(z)
% log(mean(exp(z))) without overflow
m = max(z);
y = m + log(mean(exp(z - m)));
end
