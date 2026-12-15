function m = ic_scalp_average(vals, icawinv)
% ic_scalp_average  Scalp map of a measure computed on independent components:
%   at each channel, the average of the IC values, weighted by how strongly each
%   IC projects to that channel.
%
%   m = ic_scalp_average(vals, EEG.icawinv)
%
%   vals    : [ICs x 1] one value per IC (NaN: the IC is left out)
%   icawinv : [channels x ICs] mixing matrix
%   m       : [channels x 1], in the unit of vals and within their range
%
% The weights are the absolute values of icawinv with each IC's map scaled to
% unit RMS, because the sign and scale of an IC are arbitrary. Multiplying the
% values by icawinv itself (a back-projection) is meant for activations: applied
% to an entropy or an exponent, it gives a map that changes when an IC is
% flipped, and values the measure cannot take, such as negative distances.
%
% Every IC counts equally, whatever its variance, so that blinks do not dominate.
% IC maps overlap widely: the result is smoother and has a narrower range than
% the IC values. Use the dipoles or the IC values themselves for localization.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
vals = double(vals(:));
W = abs(double(icawinv));
W = W ./ sqrt(mean(W.^2, 1));
ok = isfinite(vals) & all(isfinite(W), 1).';      % an empty map (all 0) is NaN here
W = W(:, ok); vals = vals(ok);
m = (W * vals) ./ sum(W, 2);
if isempty(vals), return, end
m = min(max(m, min(vals)), max(vals));            % rounding: equal values give an exactly flat map
end
