% export_sample_spectra.m - spectra of the sample dataset for the lambdacurve check
%
% Writes validation_lambdacurve/sample_spectra.mat: the Welch PSD of every
% channel of ascent_sample_data.set (1-50 Hz, 4-s Hann windows, 50% overlap,
% compute_psd as ascent_compute calls it). make_reference.py then runs the
% Python reference (lambdacurve) on these spectra and writes
% tests/lambdacurve_reference.mat, which tests/test_lambda_rules.m reads.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

root    = fileparts(fileparts(mfilename('fullpath')));
eegRoot = fullfile(fileparts(root), 'eeglab');
addpath(eegRoot); eeglab('nogui');   % not genpath: EEGLAB warns at its next start
addpath(root); addpath(fullfile(root, 'functions'));

EEG = pop_loadset('filename', 'ascent_sample_data.set', 'filepath', root);
[psd, freqs] = compute_psd(double(EEG.data), EEG.srate, 'freqRange', [1 50], 'winSec', 4, ...
    'overlap', 0.5, 'window', 'hann', 'detrend', true, 'Parallel', false, 'Progress', false);
labels = {EEG.chanlocs.labels};
srate = EEG.srate;
save(fullfile(root, 'validation_lambdacurve', 'sample_spectra.mat'), 'psd', 'freqs', 'labels', 'srate');
fprintf('sample_spectra.mat: %d channels x %d bins (%g-%g Hz)\n', size(psd), freqs(1), freqs(end));
