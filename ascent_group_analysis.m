% ascent_group_analysis - Group-level statistical analysis script for the ASCENT EEGLAB plugin.
%
% This script documents the preprocessing (commented out) of 64-channel EEG data (Biosemi) for two conditions 
%(eyes-closed and eyes-open), computes a broad range of entropy, complexity, 
% and aperiodic measures using the ASCENT plugin, and performs nonparametric 
% group-level statistical comparisons with multiple comparison correction (MCC). 
% Results are saved as figures and CSV summary tables.
%
% USAGE:
%   Run section by section or as a full script after setting data_path and
%   parameters at the top. Preprocessed .set files must already exist in
%   the eyes_closed/ and eyes_open/ subdirectories of data_path.
%
% WORKFLOW:
%   1. Compute all ASCENT measures per subject for each condition
%   2. Save outputs to .mat files per condition
%   3. Reload, reorganize electrode order (front-to-back), and align conditions
%   4. Run nonparametric paired permutation t-tests per measure
%   5. Apply MCC (cluster-based or TFCE) and visualize significant effects
%   6. Export figures (.fig, .png) and cluster summary tables (.csv)
%   7. Optional: surrogate test on the group (run_surrogates, see below)
%   8. Alpha power under both background rules (subtracted, lambda = 0, and
%      divided, lambda = 1) and the crossover lambda* (ascent_lambda_curve)
%
% KEY PARAMETERS (set at top of script):
%   num_scales  - number of scale factors for multiscale measures (default: 30)
%   num_chan    - number of EEG channels (default: 64)
%   coarsing    - coarse-graining operator: 'sd' and 'mean' were run for the paper
%   nPerm       - number of permutations for null distribution (2000)
%   alpha       - significance threshold (0.05)
%   ct          - central tendency for test statistic: 'mean' (standard
%                 paired t-test) or 'trimmed mean' (Yuen t-test)
%   grp_type    - 'dpt' (dependent/paired) or 'idpt' (independent)
%   mcc_type    - MCC method: 0=uncorrected, 1=t-max, 2=cluster, 3=TFCE
%   run_surrogates - also run the surrogate test (default: false; it takes hours)
%   surr_chans  - channels of the surrogate test (default: F3 Fz F4 Cz P3 Pz P4 Oz)
%   surr_n      - surrogates per recording (default: 19, rank p-values down to .05)
%   surr_measures - measures tested, with the settings of the group run
%                 (default: SampEn, FuzzEn, MSE, mMSE, MFE, RCMFE)
%
% SURROGATE TEST (optional):
%   Each measure is recomputed on surr_n 'gaussphase' surrogates of each
%   recording (seed = recording index; see ascent_compute), and four quantities
%   are compared between EC and EO: raw (the measure of the recording), orig
%   (the measure of the signal tested: the segment whose ends match, rank-
%   transformed to a Gaussian), smean (its mean over the surrogates, which keep
%   its spectrum and cross-spectra) and diff (orig - smean, what the spectrum
%   does not explain). Per condition, diff is also tested against zero. An EC-EO
%   effect in raw and smean but not in diff is explained by the spectrum. The
%   surrogates are stationary, so a diff beyond the spectrum can come from
%   non-stationarity as well as from nonlinear dynamics.
%
% MEASURES COMPUTED:
%   Single-scale : SampEn, FuzzEn, ExSEnt (HD, HA, HDA), HigFracDim,
%                  Aperiodic exponent and offset, raw and corrected PSD
%   Multiscale   : MSE, mMSE, MFE, RCMFE
%   (Multivariate measures RCmvMFE are available but commented out to
%    reduce computation time and they are not directly comparable to the other measures)
%
% REQUIREMENTS:
%   - MATLAB R2024a or later (functions defined inside the script)
%   - EEGLAB (Delorme & Makeig, 2004): https://sccn.ucsd.edu/eeglab
%       Plugins required: clean_rawdata, ICLabel, Picard (for preprocessing)
%   - ASCENT EEGLAB plugin: https://github.com/amisepa/ascent
%   - EEG Robust Statistics toolbox (Cannard, 2025): https://github.com/amisepa/eeg_robust_statistics
%       Provides: run_stats_permutation, compute_mcc, pull_clusters,
%                 plot_results, plot_clusters, progressbar
%   - Signal Processing, Statistics and Machine Learning, Image Processing and
%     Parallel Computing Toolboxes (the last two for the statistics)
%
% OUTPUTS:
%   ascent_outputs_EC_<coarsing>_<outputs_tag>.mat - EC measures (all subjects)
%   ascent_outputs_EO_<coarsing>_<outputs_tag>.mat - EO measures (all subjects)
%   figures/group_results/                - figures (.fig, .png) and cluster
%                                           summary tables (.csv) per measure
%   ascent_surrogates_<outputs_tag>/      - surrogate test (optional): one folder
%                                           per measure with one file per recording,
%                                           and surrogate_stats_<coarsing>.mat
%
% NOTES:
%   - Scale s=1 is excluded from MSE, mMSE and MFE, and from RCMFE with SD
%     coarse-graining; RCMFE with mean coarse-graining keeps it.
%   - MSE and MFE use a scale-wise tolerance ('zNorm', 1); RCMFE a fixed one.
%   - mMSE is computed with low-pass filt-skip (the plugin default), and with
%     band-pass filt-skip as a check (Kosciessa et al., 2020); coarse-graining
%     does not apply to it. Scale labels give the frequencies kept (Hz).
%   - Results are written to the .mat files below; the preprocessed .set files
%     are not overwritten ('save', 'never').
%   - PSD statistics are run on dB values (10*log10).
%   - The aperiodic fit is run in fixed mode.
%
% REFERENCES:
%   Cannard, C., & Delorme, A. (2026). Introducing the ASCENT EEGLAB plugin:
%     Aperiodic Signal Complexity Estimation for Neurophysiological Time series.
%     Entropy, 28(12), 1301. https://doi.org/10.3390/e28121301
%
%   Delorme, A., & Makeig, S. (2004). EEGLAB: An open source toolbox for
%     analysis of single-trial EEG dynamics including independent component
%     analysis. Journal of Neuroscience Methods, 134, 9-21.
%
%   Groppe, D.M., Urbach, T.P., & Kutas, M. (2011). Mass univariate analysis
%     of event-related brain potentials/fields I: A critical tutorial review.
%     Psychophysiology, 48, 1711-1725.
%
%   Maris, E., & Oostenveld, R. (2007). Nonparametric statistical testing of
%     EEG- and MEG-data. Journal of Neuroscience Methods, 164, 177-190.
%
%   Pernet, C.R., et al. (2015). Cluster-based computational methods for mass
%     univariate analyses of event-related brain potentials/fields: A simulation
%     study. Journal of Neuroscience Methods, 250, 85-93.
%
%   Smith, S.M., & Nichols, T.E. (2009). Threshold-free cluster enhancement:
%     Addressing problems of smoothing, threshold dependence and localisation
%     in cluster inference. NeuroImage, 44, 83-98.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).
% Contact : ccannard@pm.me
% GitHub  : https://github.com/amisepa/ascent

clear; close all; clc
pluginPath = fileparts(mfilename('fullpath'));
data_path = fullfile(fileparts(fileparts(pluginPath)), 'biosemi_data');   % the group data: edit for your setup
outputs_tag = 'v23';   % output file names. 'new' = the cached outputs behind the published figures

% Surrogate test (optional, see SURROGATE TEST above): hours of computation
run_surrogates = false;
surr_chans     = {'F3','Fz','F4','Cz','P3','Pz','P4','Oz'};
surr_n         = 19;    % surrogates per recording
surr_measures  = {'SampEn', 'FuzzEn', 'MSE', 'mMSE', 'MFE', 'RCMFE'};   % not Aperiodic

addpath(fullfile(pluginPath, 'functions'))
cd(pluginPath)
eeglab; close


%% Compute on whole group - Eyes closed (EC) condition

coarsing 	= 'sd'; 	% 'mean' and 'sd' were run for the paper

%------ PARAMETERS -------------------------
num_scales 	= 30; 		% 30 scales were run for the paper
num_chan 	= 64;
opts 		= {'vis', false, 'save', 'never', 'spectralcovariates', false};
% ------------------------------------------

cd(fullfile(data_path, 'eyes_closed'))
filenames = {dir('*.bdf').name}';
num_files = length(filenames);

SampEn = nan(num_chan, num_files);
ExSEnt1 = nan(num_chan, num_files);
ExSEnt2 = nan(num_chan, num_files);
ExSEnt3 = nan(num_chan, num_files);
FuzzEn = nan(num_chan, num_files);
FracDim = nan(num_chan, num_files);
Exponent = nan(num_chan, num_files);
Offset = nan(num_chan, num_files);
PSD = [];   % size set by the PSD settings
PSD_corr = [];   % size set by the PSD settings
MSE = nan(num_chan, num_scales-1, num_files);
mMSE = nan(num_chan, num_scales-1, num_files);
MFE = nan(num_chan, num_scales-1, num_files);
mMSE_bp = nan(num_chan, num_scales-1, num_files);
AlphaRaw = nan(num_chan, num_files);
AlphaOsc = nan(num_chan, num_files);
RCMFE = nan(num_chan, num_scales - ~strcmp(coarsing, 'mean'), num_files);   % scale 1 with mean only
% RCmvMFE = nan(num_chan, num_scales, num_files);
progressbar('Processing and computing measures for eyes-closed condition')
for iFile = 1:num_files

    disp('')
    fprintf('--------------------------------------------------------\n')
    fprintf('                        SUBJECT %g/%g \n', iFile, num_files)
    fprintf('--------------------------------------------------------\n')
    disp('')

    progressbar(iFile / num_files);

    % EEG = pop_biosig(filenames{iFile});
    % EEG = pop_resample(EEG, 256);
    % EEG = pop_select( EEG, 'chantype',{'EEG'});
    % EEG = pop_chanedit(EEG, {'lookup','standard_1005.elc'});
    % EEG = reorder_channels(EEG);
    % EEG = ref_infinity(EEG);
    % EEG = pop_eegfiltnew(EEG, 'locutoff',1);
    % % EEG = pop_eegfiltnew(EEG, 'locutoff',59,'hicutoff',61,'revfilt',1);
    % EEG = pop_eegfiltnew(EEG,'hicutoff',50);
    % oriEEG = EEG;
    % EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion',5,'ChannelCriterion',0.75, ...
    %     'LineNoiseCriterion',5,'Highpass','off','BurstCriterion',40, ...
    %     'WindowCriterion','off','BurstRejection','off','Distance','Euclidian', ...
    %     'WindowCriterionTolerances','off');
    % % vis_artifacts(EEG,oriEEG);
    % EEG = pop_interp(EEG, oriEEG.chanlocs, 'spherical');
    % dataRank = sum(eig(cov(double(EEG.data'))) > 1e-7);
    % EEG = pop_runica(EEG, 'icatype', 'picard', 'mode', 'standard', ...
    %     'maxiter', 500, 'pca', dataRank);
    % EEG = pop_iclabel(EEG, 'default');
    % EEG = pop_icflag(EEG, [NaN NaN;0.9 1;0.9 1;0.95 1;0.95 1;0.9 1;NaN NaN]);
    % % pop_selectcomps(EEG, 1:24);
    % EEG = pop_subcomp(EEG, [], 0);
    % % pop_eegplot(EEG,1,1,1);
    
    % Load if already preprocessed
    EEG = pop_loadset('filepath', fullfile(data_path, 'eyes_closed'), 'filename', sprintf('%s.set', filenames{iFile}(1:end-4)));

    % Compute complexity measures
    EEG = ascent_compute(EEG, 'measure', 'SampEn', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'ExSEnt', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'FuzzEn', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'HigFracDim', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'Aperiodic', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'MSE', 'num_scales', num_scales, 'coarsing', coarsing, 'zNorm', 1, opts{:});
    EEG = ascent_compute(EEG, 'measure', 'mMSE', 'num_scales', num_scales, opts{:});   % low-pass
    mMSE(:,:,iFile) = EEG.ascent.mMSE.data;
    scales_bounds = EEG.ascent.mMSE.scales;
    EEG = ascent_compute(EEG, 'measure', 'mMSE', 'num_scales', num_scales, ...
        'filter_mode', 'narrowband', 'StartPoints', 'average', opts{:});   % check, as in the paper
    mMSE_bp(:,:,iFile) = EEG.ascent.mMSE.data;
    scales_bounds_bp = EEG.ascent.mMSE.scales;
    EEG = ascent_compute(EEG, 'measure', 'MFE', 'num_scales', num_scales, 'coarsing', coarsing, 'zNorm', 1, opts{:});
    % EEG = ascent_compute(EEG, 'measure', 'CMFE', 'num_scales', num_scales, 'coarsing', coarsing, 'vis', false);
    EEG = ascent_compute(EEG, 'measure', 'RCMFE', 'num_scales', num_scales, 'coarsing', coarsing, ...
        'IncludeScale1', strcmp(coarsing, 'mean'), opts{:});
    % EEG = ascent_compute(EEG, 'measure', 'RCmvMFE', 'num_scales', num_scales, 'coarsing', coarsing, 'vis', false);

    % ascent_plot(EEG.ascent.MSE.data, EEG.chanlocs, 'mse', EEG.ascent.MSE.scales);
    % ascent_plot(EEG.ascent.MFE.data, EEG.chanlocs, 'RCMFE', EEG.ascent.MFE.scales);
    % ascent_plot(EEG.ascent.RCMFE.data, EEG.chanlocs, 'RCMFE', EEG.ascent.RCMFE.scales);
    % ascent_plot(EEG.ascent.ExSEnt.data, EEG.chanlocs, 'exsent', []);
    
    % Save for running entropy on ICA time series later
    % EEG = pop_saveset(EEG, 'filepath', fullfile(data_path, 'eyes_closed'), 'filename', sprintf('%s.set', filenames{iFile}(1:end-4)));

    SampEn(:,iFile) = EEG.ascent.SampEn.data;
    ExSEnt1(:,iFile) = EEG.ascent.ExSEnt.data.HD;
    ExSEnt2(:,iFile) = EEG.ascent.ExSEnt.data.HA;
    ExSEnt3(:,iFile) = EEG.ascent.ExSEnt.data.HDA;
    FuzzEn(:,iFile) = EEG.ascent.FuzzEn.data;
    FracDim(:,iFile) = EEG.ascent.HigFracDim.data;
    Exponent(:,iFile) = EEG.ascent.Aperiodic.data.exponent;
    Offset(:,iFile) = EEG.ascent.Aperiodic.data.offset;
    AlphaRaw(:,iFile) = EEG.ascent.Aperiodic.data.alpha_raw;
    AlphaOsc(:,iFile) = EEG.ascent.Aperiodic.data.alpha_osc;
    PSD(:,:,iFile) = EEG.ascent.Aperiodic.data.psd;
    PSD_corr(:,:,iFile) = EEG.ascent.Aperiodic.data.psd_corrected;
    freqs = EEG.ascent.Aperiodic.data.freqs;
    MSE(:,:,iFile) = EEG.ascent.MSE.data;
    MFE(:,:,iFile) = EEG.ascent.MFE.data;
    % CMFE(:,:,iFile) = EEG.ascent.CMFE.data;
    RCMFE(:,:,iFile) = EEG.ascent.RCMFE.data;
    % RCmvMFE(:,:,iFile) = EEG.ascent.RCmvMFE.data;

    chanlocs = EEG.chanlocs;
    scales = EEG.ascent.MSE.scales;

    save(fullfile(data_path, sprintf('ascent_outputs_EC_%s_%s.mat', coarsing, outputs_tag)), ...
        "SampEn", "ExSEnt1", "ExSEnt2", "ExSEnt3", "FuzzEn", "FracDim", ...
        "Exponent", "Offset", "AlphaRaw", "AlphaOsc", "PSD", "PSD_corr", "freqs", ...
        "MSE", "MFE", "mMSE", "mMSE_bp", "RCMFE", ...
        'chanlocs', 'scales', 'scales_bounds', 'scales_bounds_bp')

end
disp("Done computing on the whole group for eyes-closed condition!")

% Check there are no NaNs in any measure (all scales, all channels)
check_nans(struct('SampEn', SampEn, 'FuzzEn', FuzzEn, 'ExSEnt1', ExSEnt1, 'ExSEnt2', ExSEnt2, ...
    'ExSEnt3', ExSEnt3, 'FracDim', FracDim, 'Exponent', Exponent, 'Offset', Offset, ...
    'MSE', MSE, 'MFE', MFE, 'mMSE', mMSE, 'mMSE_bp', mMSE_bp, 'RCMFE', RCMFE), filenames);


% Compute on whole group - Eyes opened (EO) condition
cd(fullfile(data_path, 'eyes_open'))
filenames = {dir('*.bdf').name}';
num_files = length(filenames);

SampEn = nan(num_chan, num_files);
ExSEnt1 = nan(num_chan, num_files);
ExSEnt2 = nan(num_chan, num_files);
ExSEnt3 = nan(num_chan, num_files);
FuzzEn = nan(num_chan, num_files);
FracDim = nan(num_chan, num_files);
Exponent = nan(num_chan, num_files);
Offset = nan(num_chan, num_files);
PSD = [];   % size set by the PSD settings
PSD_corr = [];   % size set by the PSD settings
MSE = nan(num_chan, num_scales-1, num_files);
mMSE = nan(num_chan, num_scales-1, num_files);
MFE = nan(num_chan, num_scales-1, num_files);
% CMFE = nan(num_chan, num_scales, num_files);
mMSE_bp = nan(num_chan, num_scales-1, num_files);
AlphaRaw = nan(num_chan, num_files);
AlphaOsc = nan(num_chan, num_files);
RCMFE = nan(num_chan, num_scales - ~strcmp(coarsing, 'mean'), num_files);   % scale 1 with mean only
% RCmvMFE = nan(num_chan, num_scales, num_files);
progressbar('Processing and computing measures for eyes-open condition')
for iFile = 1:num_files
    disp('')
    fprintf('--------------------------------------------------------\n')
    fprintf('                        SUBJECT %g/%g \n', iFile, num_files)
    fprintf('--------------------------------------------------------\n')
    disp('')

    progressbar(iFile / num_files);

    % EEG = pop_biosig(filenames{iFile});
    % EEG = pop_resample(EEG, 256);
    % EEG = pop_select( EEG, 'chantype',{'EEG'});
    % EEG = pop_chanedit(EEG, {'lookup','standard_1005.elc'});
    % EEG = reorder_channels(EEG);
    % EEG = ref_infinity(EEG);
    % EEG = pop_eegfiltnew(EEG, 'locutoff',1);
    % % EEG = pop_eegfiltnew(EEG, 'locutoff',59,'hicutoff',61,'revfilt',1);
    % EEG = pop_eegfiltnew(EEG,'hicutoff',50);
    % oriEEG = EEG;
    % EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion',5,'ChannelCriterion',0.75, ...
    %     'LineNoiseCriterion',5,'Highpass','off','BurstCriterion',40, ...
    %     'WindowCriterion','off','BurstRejection','off','Distance','Euclidian', ...
    %     'WindowCriterionTolerances','off');
    % % vis_artifacts(EEG,oriEEG);
    % EEG = pop_interp(EEG, oriEEG.chanlocs, 'spherical');
    % dataRank = sum(eig(cov(double(EEG.data'))) > 1e-7);
    % EEG = pop_runica(EEG, 'icatype', 'picard', 'mode', 'standard', ...
    %     'maxiter', 500, 'pca', dataRank);
    % EEG = pop_iclabel(EEG, 'default');
    % EEG = pop_icflag(EEG, [NaN NaN;0.9 1;0.9 1;0.95 1;0.95 1;0.9 1;NaN NaN]);
    % % pop_selectcomps(EEG, 1:24);
    % EEG = pop_subcomp(EEG, [], 0);
    % % pop_eegplot(EEG,1,1,1);

    % % Load if already processed
    EEG = pop_loadset('filepath', fullfile(data_path, 'eyes_open'), 'filename', sprintf('%s.set', filenames{iFile}(1:end-4)));

    % Compute complexity measures
    EEG = ascent_compute(EEG, 'measure', 'SampEn', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'ExSEnt', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'FuzzEn', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'HigFracDim', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'Aperiodic', opts{:});
    EEG = ascent_compute(EEG, 'measure', 'MSE', 'num_scales', num_scales, 'coarsing', coarsing, 'zNorm', 1, opts{:});
    EEG = ascent_compute(EEG, 'measure', 'mMSE', 'num_scales', num_scales, opts{:});   % low-pass
    mMSE(:,:,iFile) = EEG.ascent.mMSE.data;
    scales_bounds = EEG.ascent.mMSE.scales;
    EEG = ascent_compute(EEG, 'measure', 'mMSE', 'num_scales', num_scales, ...
        'filter_mode', 'narrowband', 'StartPoints', 'average', opts{:});   % check, as in the paper
    mMSE_bp(:,:,iFile) = EEG.ascent.mMSE.data;
    scales_bounds_bp = EEG.ascent.mMSE.scales;
    EEG = ascent_compute(EEG, 'measure', 'MFE', 'num_scales', num_scales, 'coarsing', coarsing, 'zNorm', 1, opts{:});
    % EEG = ascent_compute(EEG, 'measure', 'CMFE', 'num_scales', num_scales, 'coarsing', coarsing, 'vis', false);
    EEG = ascent_compute(EEG, 'measure', 'RCMFE', 'num_scales', num_scales, 'coarsing', coarsing, ...
        'IncludeScale1', strcmp(coarsing, 'mean'), opts{:});
    % EEG = ascent_compute(EEG, 'measure', 'RCmvMFE', 'num_scales', num_scales, 'coarsing', coarsing, 'vis', false);
    % 
    % % Save for running entropy on ICA time series later
    % EEG = pop_saveset(EEG, 'filepath', fullfile(data_path, 'eyes_open'), 'filename', sprintf('%s.set', filenames{iFile}(1:end-4)));

    SampEn(:,iFile) = EEG.ascent.SampEn.data;
    ExSEnt1(:,iFile) = EEG.ascent.ExSEnt.data.HD;
    ExSEnt2(:,iFile) = EEG.ascent.ExSEnt.data.HA;
    ExSEnt3(:,iFile) = EEG.ascent.ExSEnt.data.HDA;
    FuzzEn(:,iFile) = EEG.ascent.FuzzEn.data;
    FracDim(:,iFile) = EEG.ascent.HigFracDim.data;
    Exponent(:,iFile) = EEG.ascent.Aperiodic.data.exponent;
    Offset(:,iFile) = EEG.ascent.Aperiodic.data.offset;
    AlphaRaw(:,iFile) = EEG.ascent.Aperiodic.data.alpha_raw;
    AlphaOsc(:,iFile) = EEG.ascent.Aperiodic.data.alpha_osc;
    PSD(:,:,iFile) = EEG.ascent.Aperiodic.data.psd;
    PSD_corr(:,:,iFile) = EEG.ascent.Aperiodic.data.psd_corrected;
    freqs = EEG.ascent.Aperiodic.data.freqs;
    MSE(:,:,iFile) = EEG.ascent.MSE.data;
    MFE(:,:,iFile) = EEG.ascent.MFE.data;
    % CMFE(:,:,iFile) = EEG.ascent.CMFE.data;
    RCMFE(:,:,iFile) = EEG.ascent.RCMFE.data;
    % RCmvMFE(:,:,iFile) = EEG.ascent.RCmvMFE.data;

    chanlocs = EEG.chanlocs;
    scales = EEG.ascent.MSE.scales;

    save(fullfile(data_path, sprintf('ascent_outputs_EO_%s_%s.mat', coarsing, outputs_tag)), ...
        "SampEn", "ExSEnt1", "ExSEnt2", "ExSEnt3", "FuzzEn", "FracDim", ...
        "Exponent", "Offset", "AlphaRaw", "AlphaOsc", "PSD", "PSD_corr", "freqs", ...
        "MSE", "MFE", "mMSE", "mMSE_bp", "RCMFE", ...
        'chanlocs', 'scales', 'scales_bounds', 'scales_bounds_bp')

end
disp("Done computing on the whole group for eyes-open condition!")

% Check there are no NaNs in any measure (all scales, all channels)
check_nans(struct('SampEn', SampEn, 'FuzzEn', FuzzEn, 'ExSEnt1', ExSEnt1, 'ExSEnt2', ExSEnt2, ...
    'ExSEnt3', ExSEnt3, 'FracDim', FracDim, 'Exponent', Exponent, 'Offset', Offset, ...
    'MSE', MSE, 'MFE', MFE, 'mMSE', mMSE, 'mMSE_bp', mMSE_bp, 'RCMFE', RCMFE), filenames);

gong

%% Surrogate test on the whole group (optional: run_surrogates at the top)
% Each measure of surr_measures, with the settings used above, on surr_n
% surrogates of each recording, on the channels surr_chans. Recordings are
% numbered as in the loops above (EC 1-40, then EO 41-80) and the number is the
% seed of their surrogates. One file per recording and measure, so a stopped
% run resumes where it was.

if run_surrogates
    if ~exist('coarsing', 'var'), coarsing = 'sd'; end      % as set above
    if ~exist('num_scales', 'var'), num_scales = 30; end
    surr_path = fullfile(data_path, ['ascent_surrogates_' outputs_tag]);

    conds = {'eyes_closed', 'eyes_open'};
    rec = struct('cond', {}, 'dir', {}, 'file', {}, 'subject', {});
    for c = 1:2
        f = {dir(fullfile(data_path, conds{c}, '*.bdf')).name}';
        for i = 1:numel(f)
            rec(end+1) = struct('cond', c, 'dir', fullfile(data_path, conds{c}), ... %#ok<AGROW>
                'file', [f{i}(1:end-4) '.set'], 'subject', extractBefore(f{i}, '_'));   % ID before '_'
        end
    end

    if isempty(gcp('nocreate')), parpool('Processes'); end
    for iM = 1:numel(surr_measures)
        [label, args] = surrogate_settings(surr_measures{iM}, coarsing, num_scales);
        outdir = fullfile(surr_path, label);
        if ~exist(outdir, 'dir'), mkdir(outdir); end

        % A rerun skips the recordings already done, so it must not change the settings
        settings_now = struct('args', {args}, 'chans', {surr_chans}, 'n', surr_n);
        sf = fullfile(outdir, 'settings.mat');
        if exist(sf, 'file')
            assert(isequal(load(sf), settings_now), ['Surrogate test, %s: the settings differ ' ...
                'from those of the files in %s'], label, outdir);
        else
            save(sf, '-struct', 'settings_now');
        end

        todo = find(arrayfun(@(k) ~exist(fullfile(outdir, sprintf('rec_%02d.mat', k)), 'file'), 1:numel(rec)));
        fprintf('Surrogate test, %s: %d of %d recordings to do\n', label, numel(todo), numel(rec));
        parfor j = 1:numel(todo)
            k = todo(j);
            try
                R = surrogate_record(rec(k), k, surr_chans, surr_n, args);
                parsave_struct(fullfile(outdir, sprintf('rec_%02d.mat', k)), R);
                fprintf('%s: recording %d (%s) done in %.0f s\n', label, k, rec(k).file, R.seconds);
            catch err
                fprintf('%s: recording %d (%s) FAILED: %s\n', label, k, rec(k).file, err.message);
            end
        end
    end
    disp("Done computing the surrogate test!")
end

%% Load, separate the data by condition, & reorganize electrodes

if ~exist('coarsing', 'var'), coarsing = 'sd'; end   % as set at the top

% Load chanlocs only
load(fullfile(data_path, sprintf('ascent_outputs_EC_%s_%s.mat', coarsing, outputs_tag)), 'chanlocs')
cd(data_path)

% Front-to-back target order
desired_order = {
    'Fp1','FPz','FP2', ...
    'AF7','AF3','AFz','AF4','AF8', ...
    'F7','F5','F3','F1','Fz','F2','F4','F6','F8', ...
    'FT7','FT8', ...
    'FC5','FC3','FC1','FCz','FC2','FC4','FC6', ...
    'T7','T8', ...
    'C5','C3','C1','Cz','C2','C4','C6', ...
    'TP7','TP8', ...
    'CP5','CP3','CP1','CPz','CP2','CP4','CP6', ...
    'P9','P7','P5','P3','P1','Pz','P2','P4','P6','P8','P10', ...
    'PO7','PO3','POz','PO4','PO8', ...
    'O1','Oz','Iz','O2'
    };

% Map current labels -> desired positions, then sort
current_labels = {chanlocs.labels};
[found, loc_in_desired] = ismember(lower(current_labels), lower(desired_order));
if ~all(found)
    missing = current_labels(~found);
    error('Missing in desired_order: %s', strjoin(missing, ', '));
end
[~, order_idx] = sort(loc_in_desired, 'ascend');

% Reorder chanlocs
chanlocs = chanlocs(order_idx);
% save(fullfile(data_path, 'chanlocs_reorganized.mat'), 'chanlocs')
disp({chanlocs.labels}')

% Load EC metrics and reorder
load(fullfile(data_path, sprintf('ascent_outputs_EC_%s_%s.mat', coarsing, outputs_tag)), ...
    'SampEn','FuzzEn','ExSEnt1','ExSEnt2','ExSEnt3','FracDim','Exponent', ...
    'Offset','PSD','PSD_corr','MSE','MFE','mMSE','RCMFE','scales','scales_bounds')  % don't reload chanlocs here!!
SampEn1  = SampEn(order_idx, :);
FuzzEn1  = FuzzEn(order_idx, :);
ExSEnt1_1  = ExSEnt1(order_idx, :);
ExSEnt1_2  = ExSEnt2(order_idx, :);
ExSEnt1_3  = ExSEnt3(order_idx, :);
FracDim1 = FracDim(order_idx, :);
Exponent1 = Exponent(order_idx,:);
Offset1 = Offset(order_idx,:);
PSD1  = PSD(order_idx, :, :);
PSD_corr1 = PSD_corr(order_idx, :, :);
MSE1     = MSE(order_idx, :, :);
MFE1     = MFE(order_idx, :, :);
mMSE1    = mMSE(order_idx, :, :);
RCMFE1   = RCMFE(order_idx, :, :);
% RCmvMFE1   = RCmvMFE(order_idx, :, :);

% Load EO metrics and reorder
load(fullfile(data_path, sprintf('ascent_outputs_EO_%s_%s.mat', coarsing, outputs_tag)), ...
    'SampEn','FuzzEn','ExSEnt1','ExSEnt2','ExSEnt3','FracDim','Exponent', ...
    'Offset','PSD','PSD_corr','freqs','MSE','MFE','mMSE','RCMFE','scales', 'scales_bounds') % don't reload chanlocs here!!
SampEn2  = SampEn(order_idx, :);
FuzzEn2  = FuzzEn(order_idx, :);
ExSEnt2_1  = ExSEnt1(order_idx, :);
ExSEnt2_2  = ExSEnt2(order_idx, :);
ExSEnt2_3  = ExSEnt3(order_idx, :);
FracDim2 = FracDim(order_idx, :);
Exponent2 = Exponent(order_idx,:);
Offset2 = Offset(order_idx,:);
PSD2 = PSD(order_idx, :, :);
PSD_corr2 = PSD_corr(order_idx, :, :);
MSE2     = MSE(order_idx, :, :);
MFE2     = MFE(order_idx, :, :);
mMSE2    = mMSE(order_idx, :, :);
RCMFE2   = RCMFE(order_idx, :, :);
% RCmvMFE2   = RCmvMFE(order_idx, :, :);

%% --------- PARAMETERS ---------------------------------------

nPerm       = 2000;       % number of permutations for H0
alpha       = 0.05;       % NaN to show maps of p-values
ct          = 'mean';        % central tendency method ('mean' for normal t-test, 'trimmed mean' for Yuen t-test)
grp_type    = 'dpt';   % groupe is dependent ('dpt') or independent ('idpt')
mcc_type    = 2;       % 0 = uncorrected; 1 = t-max; 2 = cluster; 3 = TFCE
mccTag      = mcc_label(mcc_type);   % in the output file names

outputs_path = fullfile(pluginPath, 'figures', 'group_results'); mkdir(outputs_path)

% load(fullfile(data_path,'chanlocs_reorganized.mat'), 'chanlocs')
% load colormap_bwr.mat; dmap(1,:) = [0.9 0.9 0.9]; % set NaNs to grey
rdbu_cmap   = interp1([1;128;256],[0.698 0.094 0.168;1 1 1;0.129 0.400 0.675],(1:256)','linear');
dmap        = flipud(max(0,min(1,rdbu_cmap)));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% [chan x 1 x subj]: as [chan x subj] the statistics code takes the channel list
% for a time axis and clusters consecutive list entries instead of scalp neighbours
uni = @(x) reshape(x, size(x,1), 1, []);

%% --------- UNISCALES ---------------------------------------

figure('Name', 'Results: Uniscale measures', 'Color','w','ToolBar','none','MenuBar','none');

% SampEn
disp("------------------------------------------------------")
disp("         MEASURE: SampEn")
% nexttile
subplot(2,4,1)
% figure('color','w');
% subplot(2,1,1); title('Mean across channels')
% load('colorbrewer.mat'); colormap = colorbrewer.qual.Set3{12}./255; colormap(8,:) = [];
% rm_raincloud({trimmean(SampEn1,20,1) trimmean(SampEn2,20,1)}, colormap([5 4],:));
% legend('EC','','EO',''); xlabel('SampEn') % title('SampEn')
% subplot(2,1,2); title('Mean across subjects')
% rm_raincloud({trimmean(SampEn1,20,2) trimmean(SampEn2,20,2)}, colormap([5 4],:));
% legend('EC','','EO',''); xlabel('SampEn') % title('SampEn')
% set(findall(gcf,'type','axes'),'fontSize',10,'fontweight','bold');
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(SampEn1, SampEn2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(SampEn1), uni(SampEn2), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = 0;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("SampEn (coarse: %s)", coarsing));
    title("SampEn")
end
disp("")


% FuzzEn
disp("------------------------------------------------------")
disp("         MEASURE: FuzzEn")
% nexttile
subplot(2,4,2)
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(FuzzEn1, FuzzEn2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(FuzzEn1), uni(FuzzEn2), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = 0;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("FuzzEn (coarse: %s)", coarsing));
    title("FuzzEn")
end
disp("")

% ExSEnt1
disp("------------------------------------------------------")
disp("         MEASURE: ExSent (Duration)")
% nexttile
subplot(2,4,3)
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(ExSEnt1_1, ExSEnt2_1, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(ExSEnt1_1), uni(ExSEnt2_1), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = 0;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("ExSEnt (coarse: %s)", coarsing));
    title("ExSEnt (duration)")
end
disp("")

% ExSEnt2
disp("------------------------------------------------------")
disp("         MEASURE: ExSEnt (Amplitude)")
% nexttile
subplot(2,4,4)
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(ExSEnt1_2, ExSEnt2_2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(ExSEnt1_2), uni(ExSEnt2_2), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = NaN;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("ExSEnt (coarse: %s)", coarsing));
    title("ExSEnt (amplitude)")
end
disp("")

% ExSEnt3
disp("------------------------------------------------------")
disp("         MEASURE: ExSEnt (Duration + Amplitude)")
% nexttile
subplot(2,4,5)
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(ExSEnt1_3, ExSEnt2_3, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(ExSEnt1_3), uni(ExSEnt2_3), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% % [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = NaN;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("ExSEnt (coarse: %s)", coarsing));
    title("ExSEnt (amp + dur)")
end
disp("")

% HigFracDim
disp("------------------------------------------------------")
disp("         MEASURE: Higuchi Fractal Dimension")
% nexttile
subplot(2,4,6)
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(FracDim1, FracDim2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(FracDim1), uni(FracDim2), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = 0;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("FracDim (coarse: %s)", coarsing));
    title("HigFracDim")
end
disp("")

% Aperiodic Exponent
disp("------------------------------------------------------")
disp("         MEASURE: Aperiodic Exponent")
% nexttile
subplot(2,4,7)
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(Exponent1, Exponent2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(Exponent1), uni(Exponent2), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = 0;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("FracDim (coarse: %s)", coarsing));
    title("Aperiodic Exponent")
end
disp("")

% Aperiodic Offset
disp("------------------------------------------------------")
disp("         MEASURE: Aperiodic Offset")
% nexttile
subplot(2,4,8)
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(Offset1, Offset2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(uni(Offset1), uni(Offset2), nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
% [mask, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals,alpha,'pdep','yes');
if any(mask)
    % tvals(~mask) = 0;
    topoplot(tvals, chanlocs, 'colormap', dmap, 'pmask', mask, ...
        'verbose','off','whitebk','on');
    c = colorbar; ylabel(c,'t-values','FontWeight','bold','FontSize',12)
    % title(sprintf("FracDim (coarse: %s)", coarsing));
    title("Aperiodic Offset")
end
disp("")


% set(findall(gcf, 'type', 'axes'), 'FontSize', 12, 'FontWeight', 'bold');
set(findall(gcf, 'type', 'axes'), 'FontSize', 12, 'FontWeight', 'bold', 'CLim', [-10 10]);
saveas(gcf, fullfile(outputs_path, 'fig_uniscales.fig'));
print(gcf, fullfile(outputs_path, 'fig_uniscales.png'), '-dpng', '-r300');

%% ---------- ALPHA UNDER BOTH BACKGROUND RULES (lambda = 0 and 1) ----------
% Periodic alpha power a = T - b above a censored power-law background b, fitted
% to each saved PSD (compute_CensoredFit), and the EC - EO effect on
% ln a - lambda*ln b: lambda = 0 subtracts the background (ln a), lambda = 1
% divides it out (ln(a/b)). ascent_lambda_curve gives the effect at both ends, the
% crossover lambda* = s_a/s_b with its bootstrap interval, and the placement of
% lambda* from the 90% intervals of the two end effects: 'inside' [0 1] (both
% exclude zero, opposite signs: the sign of the effect depends on the rule),
% 'outside' (same sign) or 'undetermined'. Recordings with a <= 0 have no ln a:
% they are left out per channel and counted (n_dropped, and the shares printed).
% The saved PSDs stop at freqs(end) (40 Hz by default), so the fit ends there
% rather than at 45 Hz. Leaving out 6-25 Hz instead of 6-16 Hz is the check for
% the alpha harmonic. Writes alpha_lambda_censor<lo>-<hi>_<outputs_tag>.csv.
lam_band    = [8 13];
lam_fit     = [2 min(45, freqs(end))];
lam_censors = {[6 16], [6 25]};
lam_nboot   = 2000;
lam_labels  = {chanlocs.labels}';
[nCh, ~, nSub] = size(PSD1);
for ic = 1:numel(lam_censors)
    cen = lam_censors{ic};
    A = cell(1, 2); B = cell(1, 2);
    for cond = 1:2
        if cond == 1, P = PSD1; else, P = PSD2; end
        Pf = reshape(permute(P, [1 3 2]), nCh * nSub, []);    % [chan*subj x freqs]
        [ex, off] = compute_CensoredFit(freqs, Pf, 'FitRange', lam_fit, 'Censor', cen);
        [T, a] = compute_AperiodicBandPower(freqs, Pf, ex, off, lam_band);
        A{cond} = reshape(a, nCh, nSub);
        B{cond} = reshape(T - a, nCh, nSub);
    end
    fprintf(['Alpha %g-%g Hz over a power law fitted %g-%g Hz without %g-%g Hz: a <= 0 in ' ...
        '%.1f%% (EC) and %.1f%% (EO) of channel recordings\n'], lam_band, lam_fit, cen, ...
        100 * mean(A{1}(:) <= 0), 100 * mean(A{2}(:) <= 0));
    lnpos = @(v) log(max(v, 0) ./ (v > 0));                  % ln a, NaN where a <= 0 (left out below)
    R = cell(nCh, 1);
    for ch = 1:nCh
        la = lnpos(A{1}(ch,:)') - lnpos(A{2}(ch,:)');        % EC - EO, ln a
        lb = log(B{1}(ch,:)') - log(B{2}(ch,:)');            % EC - EO, ln b
        o = ascent_lambda_curve(la, lb, 'dropna', true, 'nboot', lam_nboot, 'seed', ch);
        R{ch} = {lam_labels{ch}, o.n, o.n_dropped, o.s_a, o.s_b, o.lam0(1), o.lam0_ci90(1), ...
            o.lam0_ci90(2), o.lam1(1), o.lam1_ci90(1), o.lam1_ci90(2), o.lam_star, o.ci(1), ...
            o.ci(2), o.lam_star_bounded, o.p_cross_in_01, o.placement};
    end
    lamTbl = cell2table(vertcat(R{:}), 'VariableNames', {'channel','n','n_dropped','s_a','s_b', ...
        'lam0','lam0_lo90','lam0_hi90','lam1','lam1_lo90','lam1_hi90','lam_star', ...
        'lam_star_lo95','lam_star_hi95','lam_star_bounded','p_cross_in_01','placement'});
    writetable(lamTbl, fullfile(outputs_path, sprintf('alpha_lambda_censor%g-%g_%s.csv', cen, outputs_tag)));
    fprintf('  EC - EO placement of lambda*: %d inside [0 1], %d outside, %d undetermined (of %d channels)\n', ...
        sum(strcmp(lamTbl.placement, 'inside')), sum(strcmp(lamTbl.placement, 'outside')), ...
        sum(strcmp(lamTbl.placement, 'undetermined')), nCh);
end

%% ---------- CORRELATION ANALYSIS ON EC-EO DIFFERENCES ----------
% This section computes the difference (EC minus EO) for each single-scale
% measure per subject, then calculates:
%   1. A global correlation matrix (channel-averaged differences)
%   2. A spatial correlation matrix of the t-maps (EC vs EO)
% Both are plotted with the circle-based style (color + size + r-value),
% including the diagonal (r=1).

% Compute difference scores (EC - EO) for each measure
% All matrices are [nChans x nSubj]
SampEn_diff  = SampEn1  - SampEn2;
FuzzEn_diff  = FuzzEn1  - FuzzEn2;
ExSEnt1_diff = ExSEnt1_1 - ExSEnt2_1;
ExSEnt2_diff = ExSEnt1_2 - ExSEnt2_2;
ExSEnt3_diff = ExSEnt1_3 - ExSEnt2_3;
FracDim_diff = FracDim1 - FracDim2;
Exponent_diff= Exponent1 - Exponent2;
Offset_diff  = Offset1  - Offset2;

% List of measure names and corresponding difference matrices
measureNames = {'SampEn','FuzzEn','ExSEnt (HD)','ExSEnt (HA)','ExSEnt (HDA)',...
                'HigFracDim','Aperiodic Exponent','Aperiodic Offset'};
measureData  = {SampEn_diff, FuzzEn_diff, ExSEnt1_diff, ExSEnt2_diff, ...
                ExSEnt3_diff, FracDim_diff, Exponent_diff, Offset_diff};
nMeasures = numel(measureNames);
nChans = size(measureData{1}, 1);

% Correlation type: 'Spearman' (robust) or 'Pearson'
corrType = 'Spearman';

% ----- Global correlation matrix (channel-averaged differences) -----
% Average each difference measure across channels, then compute pairwise correlations
avgMeasures = zeros(size(measureData{1}, 2), nMeasures);  % subjects x measures
for m = 1:nMeasures
    avgMeasures(:, m) = mean(measureData{m}, 1, 'omitnan')';
end

[R_global, P_global] = corr(avgMeasures, 'Type', corrType, 'Rows', 'pairwise');

% BH-FDR correction across all unique pairs (lower triangle)
pvals_global = P_global(tril(true(nMeasures), -1));
pvals_global_fdr = bh_fdr(pvals_global);
% Rebuild FDR-corrected p-value matrix (for reference, not displayed)
P_global_fdr = ones(nMeasures);
idx = 1;
for i = 1:nMeasures
    for j = 1:i-1
        P_global_fdr(i,j) = pvals_global_fdr(idx);
        P_global_fdr(j,i) = pvals_global_fdr(idx);
        idx = idx + 1;
    end
end

% Plot global correlation matrix (circle style, with diagonal)
plot_corrmatrix_with_text(R_global, measureNames, ...
    sprintf('Global %s correlations of EC-EO differences (channel-averaged)', corrType), ...
    fullfile(outputs_path, sprintf('corr_diff_matrix_%s', corrType)));

% ----- Spatial correlation of t-maps (group-level) -----
% Recompute t-values for each measure (EC vs EO)
EC_data = {SampEn1, FuzzEn1, ExSEnt1_1, ExSEnt1_2, ExSEnt1_3, FracDim1, Exponent1, Offset1};
EO_data = {SampEn2, FuzzEn2, ExSEnt2_1, ExSEnt2_2, ExSEnt2_3, FracDim2, Exponent2, Offset2};

tvals_all = zeros(nChans, nMeasures);
for m = 1:nMeasures
    % observed t-values only: one permutation instead of nPerm
    [tvals_all(:,m), ~, ~, ~] = run_stats_permutation(uni(EC_data{m}), uni(EO_data{m}), 1, ct, grp_type);
end

% Compute spatial correlation (across channels) for each pair
[R_spatial, P_spatial] = corr(tvals_all, 'Type', corrType, 'Rows', 'pairwise');

% BH-FDR correction
pvals_spatial = P_spatial(tril(true(nMeasures), -1));
pvals_spatial_fdr = bh_fdr(pvals_spatial);
P_spatial_fdr = ones(nMeasures);
idx = 1;
for i = 1:nMeasures
    for j = 1:i-1
        P_spatial_fdr(i,j) = pvals_spatial_fdr(idx);
        P_spatial_fdr(j,i) = pvals_spatial_fdr(idx);
        idx = idx + 1;
    end
end

% Plot spatial correlation matrix (circle style, with diagonal)
plot_corrmatrix_with_text(R_spatial, measureNames, ...
    'Spatial correlation of t-maps (EC vs EO)', ...
    fullfile(outputs_path, 'spatial_corr_tmaps'));

disp('Correlation analysis complete.');

%% ---------- Helper functions ----------

function plot_corrmatrix_with_text(C, labels, title_str, save_path)
% plot_corrmatrix_with_text  Visualize a correlation matrix with colored circles
% and the correlation coefficient displayed inside each circle.
% Includes the diagonal (r=1). Uses red-blue colormap, black text.
%
% Inputs
%   C         Square correlation matrix [N x N], values in [-1, 1]
%   labels    Cell array of variable names (length N)
%   title_str Figure title
%   save_path Base path for saving .fig and .png (without extension)

if size(C,1) ~= length(labels)
    error("Labels and correlation matrix must have the same number of variables: %g", size(C,1))
end

% Use the red-blue diverging colormap
cmap = rdbu_colormap();

% Keep lower triangle AND diagonal (set upper triangle to 0 to hide)
C_full = C;
C_full(triu(true(size(C)), 1)) = 0;

% Compute center of each circle
nVar = size(C_full, 1);
x = 1 : nVar;
y = 1 : nVar;
[xAll, yAll] = meshgrid(x, y);
hide = (C_full == 0) & ~eye(nVar);
xAll(hide) = nan;

% Scale colors from -1 to 1
clrLim = [-1, 1];
Cscaled = (C_full - clrLim(1)) / range(clrLim);
colIdx = discretize(Cscaled, linspace(0, 1, size(cmap,1)));

% Scale circle size
diamLim = [0.3, 0.9];
Cscaled_abs = abs(C_full);
diamSize = Cscaled_abs * range(diamLim) + diamLim(1);

% Create figure (wider to prevent cropping)
fh = figure('Color','w', 'Position', [100 100 1000 700]);  % increased width
ax = axes(fh);
hold(ax, 'on');
colormap(cmap);

% Draw axis labels (left and bottom) – BOLD
tickvalues = 1:nVar;
% Left labels: place further left to avoid cropping long names
x_left = -1 * ones(size(tickvalues));   % moved from -0.5 to -1
text(x_left, tickvalues, labels, 'HorizontalAlignment','right', ...
    'FontSize',12, 'FontWeight','bold', 'Color','k');
% Bottom labels: place at y = nVar+1, rotated
y_bottom = (nVar + 1) * ones(size(tickvalues));
text(tickvalues, y_bottom, labels, 'HorizontalAlignment','right', ...
    'Rotation',45, 'FontSize',12, 'FontWeight','bold', 'Color','k');

% Draw circles
theta = linspace(0, 2*pi, 100);
for i = 1:numel(xAll)
    if isnan(xAll(i)), continue; end
    fill(diamSize(i)/2 * cos(theta) + xAll(i), ...
         diamSize(i)/2 * sin(theta) + yAll(i), ...
         cmap(colIdx(i),:), 'LineStyle','none');
    r_val = C_full(i);
    text(xAll(i), yAll(i), sprintf('%.2f', r_val), ...
        'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
        'FontSize', 9, 'Color', 'k', 'FontWeight','bold');
end

% Figure formatting
set(ax, 'YDir', 'reverse');
% Expand limits to show labels fully
xlim([-2, nVar+1]);   % left margin increased to -2
ylim([0.5, nVar+2]);  % bottom margin for rotated labels
cb = colorbar;
ylabel(cb, 'Correlation coefficient', 'FontSize', 12, 'FontWeight', 'bold');
clim(clrLim);
axis off;
set(findall(gcf, 'type', 'axes'), 'FontSize', 12, 'FontWeight', 'bold');
title(title_str, 'FontSize', 13, 'FontWeight', 'bold');

% Save
saveas(gcf, [save_path '.fig']);
print(gcf, [save_path '.png'], '-dpng', '-r300');
end

function cmap = rdbu_colormap()
% Red-Blue diverging colormap (256 colors)
n = 256;
half = floor(n/2);
r1 = linspace(0.019, 0.97, half)';
g1 = linspace(0.188, 0.97, half)';
b1 = linspace(0.380, 0.97, half)';
r2 = linspace(0.97, 0.698, n-half)';
g2 = linspace(0.97, 0.094, n-half)';
b2 = linspace(0.97, 0.169, n-half)';
cmap = [r1 g1 b1; r2 g2 b2];
end



function p_adj = bh_fdr(p)
% Benjamini-Hochberg FDR correction
p = p(:); n = numel(p);
[ps, ord] = sort(p);
p_adj_sorted = min(1, ps .* n ./ (1:n)');
for k = n-1:-1:1
    p_adj_sorted(k) = min(p_adj_sorted(k), p_adj_sorted(k+1));
end
p_adj = nan(n,1);
p_adj(ord) = p_adj_sorted;
end



%% %%%%%%%%%%%%%%%%%%%% MULTISCALES %%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%% PARAMETERS %%%%%%%%%%%%%%%%%%%%%%%%%%%%
% coarsing = 'sd';
nPerm = 2000;          % number of permutations for H0
alpha = 0.05;           % NaN to show maps of p-values
% ct = 'mean';            % central tendency method ('mean' for normal t-test, 'trimmed mean' for Yuen t-test)
% grp_type = 'dpt';       % groupe is dependent ('dpt') or independent ('idpt')
mcc_type = 2;         % 0 = uncorrected; 1 = t-max; 2 = cluster; 3 = TFCE
mccTag   = mcc_label(mcc_type);   % in the output file names
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% scales = scales(2:end);  % avoid frequencies filtered out by lowpass filter
num_scales = length(scales);

%% MSE

% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(MSE1, MSE2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(MSE1, MSE2, nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
if any(mask, 'all')
    [mask_clusters, summary_tbl] = pull_clusters_by_sign(mask, tvals, scales, chanlocs, ...
        'nonlinear', grp_type, {size(MSE1,3) size(MSE2,3)}, []);
    plot_results('nonlinear', 'scalp', scales, tvals, mask_clusters, chanlocs, 'main', summary_tbl);
    title("MSE")
    set(findall(gcf, 'type', 'axes'), 'FontSize', 16, 'FontWeight', 'bold');
    saveas(gcf, fullfile(outputs_path, sprintf('MSE_%s_perm_%s_main.fig', coarsing, mccTag)));
    print(gcf, fullfile(outputs_path, sprintf('MSE_%s_perm_%s_main.png', coarsing, mccTag)), '-dpng', '-r300');
    if ~isempty(mask_clusters)
        writetable(summary_tbl, fullfile(outputs_path, sprintf('MSE_%s_perm_%s_summary.csv', coarsing, mccTag)));
        hs = plot_clusters(summary_tbl, mask_clusters, tvals, MSE1 - MSE2, scales, chanlocs, 'EC - EO MSE', ...
            'DataType', 'scalp', 'Domain', 'nonlinear');
        for i = 1:numel(hs.curve)
            xlim(findobj(hs.curve{i}, 'Type', 'axes'), [2 scales(end)]);
            saveas(hs.topo{i}, fullfile(outputs_path, sprintf('MSE_%s_perm_%s_cluster-%g_topo.fig', coarsing, mccTag, i)));
            print(hs.topo{i}, fullfile(outputs_path, sprintf('MSE_%s_perm_%s_cluster-%g_topo.png', coarsing, mccTag, i)),'-dpng','-r300');
            saveas(hs.curve{i}, fullfile(outputs_path, sprintf('MSE_%s_perm_%s_cluster-%g_curve.fig', coarsing, mccTag, i)));
            print(hs.curve{i}, fullfile(outputs_path, sprintf('MSE_%s_perm_%s_cluster-%g_curve.png', coarsing, mccTag, i)),'-dpng','-r300');
        end
        % close([hs.topo{:} hs.curve{:}]) % to close figures
    end
else
    disp('MSE: no significant effect')
end


%% mMSE

% scales_bounds(1) = []; 

% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(mMSE1, mMSE2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(mMSE1, mMSE2, nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
if any(mask, 'all')
    [mask_clusters, summary_tbl] = pull_clusters_by_sign(mask, tvals, scales, chanlocs, ...
        'nonlinear', grp_type, {size(mMSE1,3) size(mMSE2,3)}, []);
    plot_results('nonlinear', 'scalp', scales, tvals, mask_clusters, chanlocs, 'main', summary_tbl);
    title("mMSE"); set(findall(gcf, 'type', 'axes'), 'FontSize', 16, 'FontWeight', 'bold'); 
    xlim([scales(1) scales(end)]);
    tick_idx = 1:2:numel(scales);
    xticks(scales(tick_idx));
    fmt_labels = cellfun(@(s) format_scale_label(s), scales_bounds(tick_idx), 'UniformOutput', false);
    xticklabels(fmt_labels);
    xtickangle(45);
    set(gca, 'FontSize', 14, 'LineWidth', 1.2);
    saveas(gcf, fullfile(outputs_path, sprintf('mMSE_%s_perm_%s_main.fig', coarsing, mccTag)));
    print(gcf, fullfile(outputs_path, sprintf('mMSE_%s_perm_%s_main.png', coarsing, mccTag)), '-dpng', '-r300');

    writetable(summary_tbl, fullfile(outputs_path, sprintf('mMSE_%s_perm_%s_summary.csv', coarsing, mccTag)));
    hs = plot_clusters(summary_tbl, mask_clusters, tvals, mMSE1 - mMSE2, scales, chanlocs, 'EC - EO mMSE', ...
        'DataType', 'scalp', 'Domain', 'nonlinear');
    for i = 1:numel(hs.curve)
        saveas(hs.topo{i}, fullfile(outputs_path, sprintf('mMSE_%s_perm_%s_cluster-%g_topo.fig', coarsing, mccTag, i)));
        print(hs.topo{i}, fullfile(outputs_path, sprintf('mMSE_%s_perm_%s_cluster-%g_topo.png', coarsing, mccTag, i)),'-dpng','-r300');
        ax = findobj(hs.curve{i}, 'Type', 'axes');
        xlim(ax, [scales(1) scales(end)]);
        tick_idx = 1:2:numel(scales);
        xticks(ax, scales(tick_idx));
        fmt_labels = cellfun(@(s) format_scale_label(s), scales_bounds(tick_idx), 'UniformOutput', false);
        xticklabels(ax, fmt_labels);
        xtickangle(ax, 45);
        set(gca, 'FontSize', 14, 'LineWidth', 1.2);
        saveas(hs.curve{i}, fullfile(outputs_path, sprintf('mMSE_%s_perm_%s_cluster-%g_curve.fig', coarsing, mccTag, i)));
        print(hs.curve{i}, fullfile(outputs_path, sprintf('mMSE_%s_perm_%s_cluster-%g_curve.png', coarsing, mccTag, i)),'-dpng','-r300');
    end
    % close([hs.topo{:} hs.curve{:}]) % to close figures
end

%% mMSE, band-pass check (outputs of this script only: older files do not have it)

vars_bp = who('-file', fullfile(data_path, sprintf('ascent_outputs_EC_%s_%s.mat', coarsing, outputs_tag)));
if ismember('mMSE_bp', vars_bp)
    bp1 = load(fullfile(data_path, sprintf('ascent_outputs_EC_%s_%s.mat', coarsing, outputs_tag)), 'mMSE_bp');
    bp2 = load(fullfile(data_path, sprintf('ascent_outputs_EO_%s_%s.mat', coarsing, outputs_tag)), 'mMSE_bp');
    bp1 = bp1.mMSE_bp(order_idx,:,:);
    bp2 = bp2.mMSE_bp(order_idx,:,:);
    rng(1);
    [tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(bp1, bp2, nPerm, ct, grp_type);
    mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
    fprintf('mMSE band-pass: %d significant cells of %d\n', nnz(mask), numel(mask));
    if any(mask, 'all')
        [~, summary_tbl] = pull_clusters_by_sign(mask, tvals, scales, chanlocs, ...
            'nonlinear', grp_type, {size(bp1,3) size(bp2,3)}, []);
        writetable(summary_tbl, fullfile(outputs_path, sprintf('mMSE_bandpass_%s_%s_perm_summary.csv', coarsing, mccTag)));
    end
end

%% MFE

% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(MFE1, MFE2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(MFE1, MFE2, nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
if any(mask, 'all')
    [mask_clusters, summary_tbl] = pull_clusters_by_sign(mask, tvals, scales, chanlocs, ...
        'nonlinear', grp_type, {size(MFE1,3) size(MFE2,3)}, []);
    plot_results('nonlinear', 'scalp', scales, tvals, mask_clusters, chanlocs, 'main', summary_tbl);
    title("MFE"); %set(get(gca,'Title'), 'Color', 'k', 'FontSize', 14, 'FontWeight', 'bold');
    saveas(gcf, fullfile(outputs_path, sprintf('MFE_%s_perm_%s_main.fig', coarsing, mccTag)));
    print(gcf, fullfile(outputs_path, sprintf('MFE_%s_perm_%s_main.png', coarsing, mccTag)), '-dpng', '-r300');

    writetable(summary_tbl, fullfile(outputs_path, sprintf('MFE_%s_perm_%s_summary.csv', coarsing, mccTag)));
    hs = plot_clusters(summary_tbl, mask_clusters, tvals, MFE1 - MFE2, scales, chanlocs, 'EC - EO MFE', ...
        'DataType', 'scalp', 'Domain', 'nonlinear');
    for i = 1:numel(hs.curve)
        xlim(findobj(hs.curve{i}, 'Type', 'axes'), [2 scales(end)]);
        saveas(hs.topo{i}, fullfile(outputs_path, sprintf('MFE_%s_perm_%s_cluster-%g_topo.fig', coarsing, mccTag, i)));
        print(hs.topo{i}, fullfile(outputs_path, sprintf('MFE_%s_perm_%s_cluster-%g_topo.png', coarsing, mccTag, i)),'-dpng','-r300');
        saveas(hs.curve{i}, fullfile(outputs_path, sprintf('MFE_%s_perm_%s_cluster-%g_curve.fig', coarsing, mccTag, i)));
        print(hs.curve{i}, fullfile(outputs_path, sprintf('MFE_%s_perm_%s_cluster-%g_curve.png', coarsing, mccTag, i)),'-dpng','-r300');
    end
    % close([hs.topo{:} hs.curve{:}]) % to close figures
end

%% RCMFE

if contains(coarsing, {'mean', 'median', 'trimmed mean'})
    scales = 1:scales(end);
    num_scales = length(scales);
    xlims_curve_plot = [1 scales(end)];
else
    if size(RCMFE1,2) > numel(scales)   % older outputs stored an empty scale 1
        RCMFE1(:,1,:) = [];
        RCMFE2(:,1,:) = [];
    end
    xlims_curve_plot = [2 scales(end)];
end

% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(RCMFE1, RCMFE2, nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(RCMFE1, RCMFE2, nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
if any(mask, 'all')
    [mask_clusters, summary_tbl] = pull_clusters_by_sign(mask, tvals, scales, chanlocs, ...
        'nonlinear', grp_type, {size(RCMFE1,3) size(RCMFE2,3)}, []);
    plot_results('nonlinear', 'scalp', scales, tvals, mask_clusters, chanlocs, 'main', summary_tbl);
    title("RCMFE"); set(findall(gcf, 'type', 'axes'), 'FontSize', 16, 'FontWeight', 'bold');
    saveas(gcf, fullfile(outputs_path, sprintf('RCMFE_%s_perm_%s_main.fig', coarsing, mccTag)));
    print(gcf, fullfile(outputs_path, sprintf('RCMFE_%s_perm_%s_main.png', coarsing, mccTag)), '-dpng', '-r300');

    writetable(summary_tbl, fullfile(outputs_path, sprintf('RCMFE_%s_perm_%s_summary.csv', coarsing, mccTag)));
    hs = plot_clusters(summary_tbl, mask_clusters, tvals, RCMFE1 - RCMFE2, scales, chanlocs, 'EC - EO RCMFE', ...
        'DataType', 'scalp', 'Domain', 'nonlinear');
    for i = 1:numel(hs.curve)
        xlim(findobj(hs.curve{i}, 'Type', 'axes'), xlims_curve_plot);
        saveas(hs.topo{i}, fullfile(outputs_path, sprintf('RCMFE_%s_perm_%s_cluster-%g_topo.fig', coarsing, mccTag, i)));
        print(hs.topo{i}, fullfile(outputs_path, sprintf('RCMFE_%s_perm_%s_cluster-%g_topo.png', coarsing, mccTag, i)),'-dpng','-r300');
        saveas(hs.curve{i}, fullfile(outputs_path, sprintf('RCMFE_%s_perm_%s_cluster-%g_curve.fig', coarsing, mccTag, i)));
        print(hs.curve{i}, fullfile(outputs_path, sprintf('RCMFE_%s_perm_%s_cluster-%g_curve.png', coarsing, mccTag, i)),'-dpng','-r300');
    end
    % close([hs.topo{:} hs.curve{:}]) % to close figures
end


%% PSD (raw)

% PSD1 = log10(PSD1);
% PSD2 = log10(PSD2);
% fprintf('PSD1 negative/zero values: %d\n', sum(PSD1(:) <= 0));
% fprintf('PSD2 negative/zero values: %d\n', sum(PSD2(:) <= 0));

% figure('color','w'); hold on 
% % plot(freqs, mean(mean(PSD1,3),1),'LineWidth',2)
% % plot(freqs, mean(mean(PSD2,3),1),'LineWidth',2)
% % title("Linear")
% plot(freqs, mean(mean(10*log10(PSD1),3),1),'LineWidth',2)
% plot(freqs, mean(mean(10*log10(PSD2),3),1),'LineWidth',2)
% title("dB-norm")
% legend('eyes-closed','eyes-open')

y_unit = 'dB';   % '\muV^2/Hz'  or 'dB'

% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(10*log10(PSD1), 10*log10(PSD2), nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(10*log10(PSD1), 10*log10(PSD2), nPerm, ct, grp_type);
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(PSD1, PSD2, nPerm, ct, grp_type);
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(PSD1, PSD2, nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
if any(mask, 'all')
    [mask_clusters, summary_tbl] = pull_clusters_by_sign(mask, tvals, freqs, chanlocs, ...
        'frequency', grp_type, {size(PSD1,3) size(PSD2,3)}, 1);
    writetable(summary_tbl, fullfile(outputs_path, 'PSD_raw_summary.csv'));

    plot_results('frequency', 'scalp', freqs, tvals, mask_clusters, chanlocs, 'main', summary_tbl);
    title('Eyes closed vs. Eyes open - Classic PSD'); 
    set(findall(gcf, 'type', 'axes'), 'FontSize', 12, 'FontWeight', 'bold');
    saveas(gcf, fullfile(outputs_path, 'PSD_raw_main.fig'));
    print(gcf, fullfile(outputs_path, 'PSD_raw_main.png'), '-dpng', '-r300');

    hs = plot_clusters(summary_tbl, mask_clusters, tvals, 10*log10(PSD1) - 10*log10(PSD2), freqs, chanlocs, ...
        'EC - EO power (dB)', 'DataType', 'scalp','Domain','Frequency');
    for i = 1:numel(hs.curve)
        saveas(hs.topo{i},  fullfile(outputs_path, sprintf('PSD_raw_cluster-%g_topo.fig', i)));
        print(hs.topo{i},   fullfile(outputs_path, sprintf('PSD_raw_cluster-%g_topo.png', i)), '-dpng', '-r300');
        saveas(hs.curve{i}, fullfile(outputs_path, sprintf('PSD_raw_cluster-%g_curve.fig', i)));
        print(hs.curve{i},  fullfile(outputs_path, sprintf('PSD_raw_cluster-%g_curve.png', i)), '-dpng', '-r300');
    end
    % close([hs.topo{:} hs.curve{:}])
end

%% PSD (Aperiodic-corrected)

% figure('color','w'); hold on 
% plot(freqs, mean(mean(PSD_corr1,3),1),'LineWidth',2)
% plot(freqs, mean(mean(PSD_corr2,3),1),'LineWidth',2)
% title("Linear")
% % plot(freqs, mean(mean(10*log10(PSD_corr1),3),1),'LineWidth',2)
% % plot(freqs, mean(mean(10*log10(PSD_corr2),3),1),'LineWidth',2)
% % title("dB-norm")
% legend('eyes-closed','eyes-open')

% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(10*log10(PSD_corr1), 10*log10(PSD_corr2), nPerm, ct, grp_type);
rng(1);  % fixed seed per test (same as make_revision_figures.m)
[tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(10*log10(PSD_corr1), 10*log10(PSD_corr2), nPerm, ct, grp_type);
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_bootstrap(PSD_corr1, PSD_corr2, nPerm, ct, grp_type);
% [tvals,pvals,tvals_H0,pvals_H0] = run_stats_permutation(PSD_corr1, PSD_corr2, nPerm, ct, grp_type);
mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, alpha, chanlocs);
if any(mask, 'all')
    [mask_clusters, summary_tbl] = pull_clusters_by_sign(mask, tvals, freqs, chanlocs, ...
        'frequency', grp_type, {size(PSD_corr1,3) size(PSD_corr2,3)}, 0.5);
    writetable(summary_tbl, fullfile(outputs_path, 'PSD_corrected_summary.csv'));

    plot_results('frequency', 'scalp', freqs, tvals, mask_clusters, chanlocs, 'main', summary_tbl);
    title('Eyes closed vs. Eyes open - Aperiodic-corrected PSD')
    set(findall(gcf, 'type', 'axes'), 'FontSize', 12, 'FontWeight', 'bold');
    saveas(gcf, fullfile(outputs_path, 'PSD_corrected_main.fig'));
    print(gcf, fullfile(outputs_path, 'PSD_corrected_main.png'), '-dpng', '-r300');

    hs = plot_clusters(summary_tbl, mask_clusters, tvals, 10*log10(PSD_corr1) - 10*log10(PSD_corr2), freqs, chanlocs, ...
        'EC - EO power (dB)', 'DataType', 'scalp', 'Domain', 'frequency');
    for i = 1:numel(hs.curve)
        saveas(hs.topo{i},  fullfile(outputs_path, sprintf('PSD_corrected_cluster-%g_topo.fig', i)));
        print(hs.topo{i},   fullfile(outputs_path, sprintf('PSD_corrected_cluster-%g_topo.png', i)), '-dpng', '-r300');
        saveas(hs.curve{i}, fullfile(outputs_path, sprintf('PSD_corrected_cluster-%g_curve.fig', i)));
        print(hs.curve{i},  fullfile(outputs_path, sprintf('PSD_corrected_cluster-%g_curve.png', i)), '-dpng', '-r300');
    end
    close([hs.topo{:} hs.curve{:}])
end


%% Surrogate test: statistics (optional: run_surrogates at the top)
% Per condition, is the data beyond its surrogates (diff against zero)? And EC
% vs EO on raw, orig, smean and diff. Channel means are tested over scales with
% max-|t| correction (sign flips), the channels x scales maps with the cluster
% test as above, and r is the correlation of the EC - EO change with the EC - EO
% change in alpha power (8-13 Hz, dB) of the same channels and recordings.

if run_surrogates
    surr_path = fullfile(data_path, ['ascent_surrogates_' outputs_tag]);
    surr_stats = struct;
    for iM = 1:numel(surr_measures)
        label = surrogate_settings(surr_measures{iM}, coarsing, []);
        F = dir(fullfile(surr_path, label, 'rec_*.mat'));
        if isempty(F), warning('Surrogate test, %s: no results in %s', label, surr_path); continue, end
        R = arrayfun(@(f) load(fullfile(f.folder, f.name)), F);
        out = surrogate_group_stats(R, label, nPerm, alpha, ct, grp_type, mcc_type);
        for fn = fieldnames(out)', surr_stats.(fn{1}) = out.(fn{1}); end
    end
    save(fullfile(surr_path, sprintf('surrogate_stats_%s.mat', coarsing)), 'surr_stats')
end


%% try with eeglab/fieldtrip

% % --- Build FieldTrip freq structures (one per subject per condition) ---
% for s = 1:size(MSE1, 3)
%     freq1{s}.label     = {chanlocs.labels}';   % [64 x 1] cell
%     freq1{s}.freq      = 1:num_scales;          % scales as pseudo-frequencies
%     freq1{s}.powspctrm = MSE1(:,:,s);           % [64 x 50]
%     freq1{s}.dimord    = 'chan_freq';
%     freq1{s}.time      = 1;                     % dummy (required by some FT versions)
% 
%     freq2{s}.label     = {chanlocs.labels}';
%     freq2{s}.freq      = 1:num_scales;
%     freq2{s}.powspctrm = MSE2(:,:,s);
%     freq2{s}.dimord    = 'chan_freq';
%     freq2{s}.time      = 1;
% end
% 
% % --- Prepare neighbours from chanlocs ---
% cfg_neigh            = [];
% cfg_neigh.method     = 'triangulation';   % or 'distance'
% cfg_neigh.elec       = chanlocs2ft(chanlocs);  % convert EEGLAB -> FT format
% neighbours           = ft_prepare_neighbours(cfg_neigh);
% 
% % --- Run cluster permutation stats ---
% cfg                       = [];
% cfg.method                = 'montecarlo';
% cfg.statistic             = 'indepsamplesT';   % or 'depsamplesT' if within-subject
% cfg.correctm              = 'cluster';         % or 'tfce'
% cfg.clusteralpha          = 0.05;
% cfg.clusterstatistic      = 'maxsum';
% cfg.tail                  = 0;                 % two-tailed
% cfg.alpha                 = alpha;
% cfg.numrandomization      = nPerm;
% cfg.neighbours            = neighbours;
% cfg.avgoverfreq           = 'no';             % keep all scales
% cfg.design                = [ones(1,size(MSE1,3)) 2*ones(1,size(MSE2,3))];
% cfg.ivar                  = 1;
% 
% stat = ft_freqstatistics(cfg, freq1{:}, freq2{:});
% 
% % stat.stat         → [64 x 50] t-values
% % stat.mask         → [64 x 50] logical significant mask
% % stat.posclusters  → struct with cluster-level p-values
% % stat.negclusters  → same for negative clusters


%% Local helper

function [masks, tbl] = pull_clusters_by_sign(mask, tvals, xaxis, chanlocs, datatype, grp_type, n, merge_thresh)
% compute_mcc forms clusters on |t|, so a significant region can hold adjacent
% positive and negative effects; pull_clusters then reports it under the sign of
% its peak. For reporting, extract positive and negative clusters separately.
% (Cluster curves in this script show the paired EC - EO difference, mean +/- 95% CI.)
masks = {}; parts = {};
for sg = [1 -1]
    ms = mask & sign(tvals) == sg;
    if ~any(ms(:)), continue, end
    [mk, tb] = pull_clusters(ms, tvals, xaxis, chanlocs, datatype, grp_type, n, merge_thresh, [], [], 'g');
    masks = [masks, mk]; parts{end+1} = tb; %#ok<AGROW>
end
if isempty(parts), tbl = table; return, end
tbl = vertcat(parts{:});
if all(ismember({'Start', 'End'}, tbl.Properties.VariableNames))   % single-scale maps have no extent
    [~, ord] = sortrows([tbl.Start tbl.End]); tbl = tbl(ord, :); masks = masks(ord);
end
tbl.Cluster = (1:height(tbl))';
end


function tag = mcc_label(mcc_type)
% Name of the multiple-comparison correction, for output file names
names = {'uncorrected', 'tmax', 'cluster', 'tfce'};
tag = names{mcc_type + 1};
end


function check_nans(S, filenames)
% Error listing every measure and file that holds a NaN (last dimension = file)
msg = {};
for f = reshape(fieldnames(S), 1, [])
    x = S.(f{1});
    bad = find(any(isnan(reshape(x, [], numel(filenames))), 1));
    if ~isempty(bad)
        msg{end+1} = sprintf('  %s: %s', f{1}, strjoin(filenames(bad), ', ')); %#ok<AGROW>
    end
end
if ~isempty(msg)
    error('NaNs in the outputs (measure: files):\n%s', strjoin(msg, newline));
end
end


function lbl = format_scale_label(s)
    nums = regexp(s, '[\d.]+', 'match');
    if numel(nums) == 2 && str2double(nums{1}) == 0   % low-pass
        lbl = sprintf('<%.2f Hz', str2double(nums{2}));
    elseif numel(nums) == 2
        lbl = sprintf('%.2f-%.2f Hz', str2double(nums{2}), str2double(nums{1}));  % flipped
    else
        lbl = sprintf('HP>%.2f Hz', str2double(nums{1}));
    end
end


function [label, args] = surrogate_settings(measure, coarsing, num_scales)
% Folder label and ascent_compute settings of a measure in the surrogate test:
% the settings of the group computation (coarse-graining for MSE, MFE and RCMFE)
switch measure
    case {'MSE', 'MFE'}
        args = {'num_scales', num_scales, 'coarsing', coarsing, 'zNorm', 1};
    case 'RCMFE'
        args = {'num_scales', num_scales, 'coarsing', coarsing, 'IncludeScale1', strcmp(coarsing, 'mean')};
    case 'mMSE'
        args = {'num_scales', num_scales};   % low-pass
    case {'SampEn', 'FuzzEn', 'ExSEnt', 'HigFracDim'}
        args = {};
    otherwise
        error('Surrogate test: no settings for %s (Aperiodic has no surrogate test).', measure);
end
args = [{'measure', measure}, args];
label = measure;
if ismember(measure, {'MSE', 'MFE', 'RCMFE'}), label = [measure '_' regexprep(coarsing, '\W', '')]; end
end


function R = surrogate_record(rec, k, chans, nSur, args)
% One recording of the surrogate test: the measure on the channels chans and its
% surrogate test (seed k), and the alpha power of the same channels (8-13 Hz, dB,
% as the plugin's PSD defaults) for the EC - EO correlations
t0 = tic;
EEG = pop_loadset('filepath', rec.dir, 'filename', rec.file, 'verbose', 'off');
if isfield(EEG, 'ascent'), EEG = rmfield(EEG, 'ascent'); end
EEG.filename = ''; EEG.filepath = '';
opt = [args, {'chanlist', chans, 'vis', false, 'parallel', false, 'progress', false, ...
    'save', 'never', 'spectralcovariates', false, 'surrogates', nSur, 'surrogateseed', k}]; %#ok<NASGU>
E = [];
txt = evalc('E = ascent_compute(EEG, opt{:});');   % console output kept in R.console
m = args{2};
[~, ci] = ismember(lower(chans), lower({EEG.chanlocs.labels}));
[psd, f] = compute_psd(double(EEG.data(ci,:)), EEG.srate, 'freqRange', [1 40], 'winSec', 4, ...
    'overlap', .5, 'window', 'hann', 'detrend', true, 'Parallel', false, 'Progress', false);
R = struct('k', k, 'cond', rec.cond, 'subject', rec.subject, 'file', rec.file);
R.chans    = chans;
R.chanlocs = EEG.chanlocs(ci);
R.raw      = E.ascent.(m).data;         % whole recording, as in the group run
R.st       = E.ascent.(m).surrogates;
R.scales   = [];
if isfield(E.ascent.(m), 'scales')
    R.scales = E.ascent.(m).scales;
    if iscell(R.scales)   % mMSE: frequency labels; the scale factors are in info (2:S in v2.2)
        if isfield(E.ascent.(m), 'info') && isfield(E.ascent.(m).info, 'scales')
            R.scales = E.ascent.(m).info.scales;
        else
            R.scales = 1 + (1:numel(R.scales));
        end
    end
end
R.alpha_db = 10*log10(mean(psd(:, f >= 8 & f <= 13), 2));
R.srate    = EEG.srate;
R.pnts     = EEG.pnts;
R.args     = args;
R.console  = txt;
R.seconds  = toc(t0);
end


function parsave_struct(fn, R)
% save() from inside parfor. Written under another name first, so that a
% stopped run does not leave a truncated file that counts as done.
[fp, name, ext] = fileparts(fn);
tmp = fullfile(fp, ['tmp_' name ext]);
save(tmp, '-struct', 'R');
movefile(tmp, fn);
end


function out = surrogate_group_stats(R, label, nPerm, pthresh, ct, grp_type, mcc_type)
% Group statistics of the surrogate test of one measure (ExSEnt: one per output).
% R: one record per recording (surrogate_record). Prints the tables, returns them.
[~, o] = sort([R.k]); R = R(o);
ch = R(1).chans; chanlocs = R(1).chanlocs;
assert(all(cellfun(@(c) isequal(c, ch), {R.chans})), 'Surrogate test, %s: recordings with different channels', label);
cond = [R.cond]; subj = {R.subject};
iEC = find(cond == 1); iEO = find(cond == 2);
[ok, loc] = ismember(subj(iEC), subj(iEO));
assert(all(ok) && numel(iEC) == numel(iEO) && numel(unique(subj(iEC))) == numel(iEC), ...
    'Surrogate test, %s: the %d EC and %d EO recordings do not pair by subject', label, numel(iEC), numel(iEO));
iEO = iEO(loc);
n = numel(iEC);
alpha_db = mean([R.alpha_db], 1)';           % [recording x 1], channel mean
da = alpha_db(iEC) - alpha_db(iEO);          % EC - EO, paired by subject
scales = R(1).scales(:)'; if isempty(scales), scales = 1; end
show = find(ismember(scales, [1 2 3 4 5 6 8 10 12 15 20 25 30]));
kept = arrayfun(@(r) r.st.n_samples / r.pnts, R);
fprintf('\n======== Surrogate test: %s (%d subjects, %d channels, %d surrogates)\n', label, n, numel(ch), R(1).st.n);
fprintf('Segments tested: %.1f%% of the samples on average (min %.1f%%)\n', 100*mean(kept), 100*min(kept));
fprintf('Alpha power EC - EO: mean %+.2f dB (SD %.2f)\n', mean(da), std(da));

if isstruct(R(1).raw), parts = fieldnames(R(1).raw)'; else, parts = {''}; end
for part = parts
    if isempty(part{1}), name = label; pick = @(x) x;
    else, name = [label '_' part{1}]; pick = @(x) x.(part{1}); fprintf('\n---- %s\n', name);
    end
    S = cellfun(pick, {R.st}, 'UniformOutput', false); S = [S{:}];
    raw = cellfun(pick, {R.raw}, 'UniformOutput', false);
    Q = struct('raw', cat(3, raw{:}), 'orig', cat(3, S.original), ...
        'smean', cat(3, S.mean), 'diff', cat(3, S.diff));   % [chan x scale x recording]
    assert(size(Q.raw, 2) == numel(scales), 'Surrogate test, %s: scales do not match the data', name);
    % Rank p and z of each channel and recording, from the saved values as the
    % current ascent_compute computes them (v2.2 centred the rank test on the
    % surrogate mean, which gives too many small p-values, and z had no sqrt(1+1/N))
    V = cat(4, S.values); O = permute(Q.orig, [1 2 4 3]);   % [chan x scale x surrogate x recording]
    nSur = size(V, 3);
    ma = mean(cat(3, V, O), 3, 'omitnan');                  % centre: all N+1 values
    P = permute((1 + sum(abs(V - ma) >= abs(O - ma), 3)) / (nSur + 1), [1 2 4 3]);
    Z = permute((O - mean(V, 3, 'omitnan')) ./ (std(V, 0, 3, 'omitnan') * sqrt(1 + 1/nSur)), [1 2 4 3]);
    res = struct('scales', scales, 'chans', {ch}, 'subjects', {subj(iEC)}, 'iEC', iEC, 'iEO', iEO, ...
        'alpha_diff', da, 'Q', Q, 'P', P, 'Z', Z);

    % Per condition: data vs surrogates. lo/hi: % of channels x recordings with
    % rank p <= pthresh below/above their surrogates
    cn = {'EC', 'EO'}; idx = {iEC, iEO};
    for c = 1:2
        I = idx{c};
        dm = permute(mean(Q.diff(:, :, I), 1), [3 2 1]);   % [subj x scale] channel mean
        [t, pf] = signflip_maxt(dm, nPerm, 1);
        lo = P(:, :, I) <= pthresh & Q.diff(:, :, I) < 0;
        hi = P(:, :, I) <= pthresh & Q.diff(:, :, I) > 0;
        fprintf('\n%s: data vs surrogates (channel mean; max-|t| over %d scales)\n', cn{c}, numel(scales));
        fprintf('%5s %8s %8s %8s %8s %8s %8s %8s %8s\n', 'scale', 'orig', 'smean', 'diff', 'med z', ...
            'lo', 'hi', 't', 'p FWER');
        for i = show
            fprintf('%5g %8.3f %8.3f %+8.3f %+8.2f %7.0f%% %7.0f%% %+8.2f %8.4f\n', scales(i), ...
                mean(Q.orig(:, i, I), 'all'), mean(Q.smean(:, i, I), 'all'), mean(dm(:, i)), ...
                median(Z(:, i, I), 'all'), 100*mean(lo(:, i, :), 'all'), 100*mean(hi(:, i, :), 'all'), t(i), pf(i));
        end
        res.vsSurr.(cn{c}) = struct('t', t, 'pFWER', pf, 'diff', mean(dm, 1), ...
            'pctLow', 100*mean(lo, [1 3]), 'pctHigh', 100*mean(hi, [1 3]));
    end

    % EC vs EO on each quantity
    for q = fieldnames(Q)'
        x1 = Q.(q{1})(:, :, iEC); x2 = Q.(q{1})(:, :, iEO);
        d  = permute(mean(x1 - x2, 1), [3 2 1]);           % [subj x scale] channel mean
        [t, pf] = signflip_maxt(d, nPerm, 1);
        r  = corr(d, da)';
        h  = 1.96 / sqrt(n - 3); rci = tanh(atanh(r) + [-h; h]);   % Fisher 95% CI
        fprintf('\nEC vs EO: %s (channel mean; max-|t| over %d scales)\n', q{1}, numel(scales));
        fprintf('%5s %8s %8s %8s %8s %8s %18s\n', 'scale', 'EC', 'EO', 'EC-EO', 't', 'p FWER', 'r alpha [95% CI]');
        for i = show
            fprintf('%5g %8.3f %8.3f %+8.3f %+8.2f %8.4f %+6.2f [%+.2f %+.2f]\n', scales(i), ...
                mean(x1(:, i, :), 'all'), mean(x2(:, i, :), 'all'), mean(d(:, i)), t(i), pf(i), ...
                r(i), rci(1, i), rci(2, i));
        end
        rng(1);  % fixed seed per test, as above
        [tvals, pvals, tvals_H0, pvals_H0] = run_stats_permutation(x1, x2, nPerm, ct, grp_type);
        mask = compute_mcc(tvals, pvals, tvals_H0, pvals_H0, mcc_type, pthresh, chanlocs);
        fprintf('Cluster test (%d channels x %d scales): max |t| %.2f, %d significant cells of %d\n', ...
            numel(ch), numel(scales), max(abs(tvals(:))), nnz(mask), numel(mask));
        tbl = table;
        if any(mask(:)) && numel(scales) > 1
            [~, tbl] = pull_clusters_by_sign(mask, tvals, scales, chanlocs, 'nonlinear', grp_type, {n n}, []);
            disp(tbl(:, {'Cluster', 'Start', 'End', 'Peak', 'Channel', 'NumElectrodes', 'Tvalue', 'ES', 'Polarity'}))
        elseif any(mask(:))   % one scale: pull_clusters_by_sign takes channels x scales maps
            sgn = {'EC < EO', 'EC > EO'};
            for sg = [-1 1]
                ms = mask & sign(tvals) == sg;
                if ~any(ms), continue, end
                fprintf('  %s: %s (peak t %+.2f)\n', sgn{(sg + 3)/2}, strjoin(ch(ms), ' '), sg*max(sg*tvals(ms)));
            end
        end
        res.ECvsEO.(q{1}) = struct('t', t, 'pFWER', pf, 'diff', mean(d, 1), 'r_alpha', r, ...
            'r_alpha_ci', rci, 'tvals', tvals, 'mask', mask, 'clusters', tbl);
    end
    out.(name) = res;
end
end


function [t, p] = signflip_maxt(d, nPerm, seed)
% One-sample t per column of d [subj x test], sign-flip permutations, max-|t| FWER.
% Sign flips leave sum(d.^2) unchanged, so each permutation needs only the mean.
d = double(d); n = size(d, 1);
ss = sum(d.^2, 1);
tstat = @(m) m ./ sqrt(max(ss - n*m.^2, 0) / (n - 1) / n);
t = tstat(mean(d, 1));
rs = RandStream('mt19937ar', 'Seed', seed);
mx = zeros(nPerm, 1); b = 1000;
for i0 = 1:b:nPerm
    k = min(b, nPerm - i0 + 1);
    S = 2 * (rand(rs, k, n) > .5) - 1;                  % [perm x subj]
    mx(i0:i0+k-1) = max(abs(tstat((S * d) / n)), [], 2);
end
p = (1 + sum(mx >= abs(t), 1)) / (nPerm + 1);
end

% function elec = chanlocs2ft(chanlocs)
%     elec.label  = {chanlocs.labels}';
%     elec.elecpos = [[chanlocs.X]' [chanlocs.Y]' [chanlocs.Z]'];
%     elec.chanpos = elec.elecpos;
%     elec.unit    = 'mm';
% end