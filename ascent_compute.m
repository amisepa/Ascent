function [EEG, com] = ascent_compute(EEG, varargin)
% ascent_compute - EEGLAB plugin to compute entropy and complexity measures
%   on M/EEG or any biosignal time series (ECG, PPG, RR intervals, etc.).
%
% USAGE:
%   EEG = ascent_compute(EEG);                        % GUI mode
%   EEG = ascent_compute(EEG, 'measure', 'RCMFE');    % name-value mode
%
% REQUIRED INPUT:
%   EEG         - EEGLAB EEG structure
%
% OPTIONAL NAME-VALUE INPUTS (all have defaults):
%
%   General:
%     'measure'          - Complexity measure to compute. One of:
%                          'SampEn', 'FuzzEn', 'ExSEnt', 'FracDim',
%                          'HigFracDim', 'EnvDFA', 'Irreversibility', 'Attractor',
%                          'Aperiodic', 'MSE', 'mMSE', 'MFE', 'CMFE', 'RCMFE',
%                          'mvFuzzEn', 'RCmvMFE'
%     'domain'           - Data to run the measure on (default: 'channel'):
%                            'channel' - scalp channel signals (EEG.data)
%                            'ica'     - independent components (EEG.icaact).
%                          ICA mode requires an existing decomposition; IC
%                          topos show the average of the IC values weighted
%                          by the IC scalp maps (see ic_scalp_average). 'chanlist' is ignored (all ICs).
%     'chanlist'         - Channel labels, e.g. {'Fz','Cz', 'POz'} or 'all' (default: all)
%                          Channel domain only.
%     'tau'              - Time lag for embedding (default: 1)
%     'm'                - Embedding dimension (default: 2)
%     'r'                - Similarity bound as fraction of SD (default: 0.15)
%     'vis'              - Plot outputs, logical (default: true)
%     'parallel'         - Use parallel computing, logical (default: true)
%     'progress'         - Track progress in console, logical (default: true)
%
%   HigFracDim:
%     'kmax'             - Largest Higuchi interval in samples (default: 16)
%
%   EnvDFA (detrended fluctuation analysis of band-limited amplitude envelopes):
%     'dfabands'         - [bands x 2] in Hz (default: [4 8; 8 13; 13 30])
%     'dfafitrange'      - [min max] window length in s used for the fit (default: []
%                          = 16 cycles of the band's lowest frequency to 30 s or 10%
%                          of the data). Use at least 2 min of data, better 5 min
%                          or more. Boundary events and epochs are not crossed.
%
%   Irreversibility (difference between the signal and its time-reversed version):
%     'irrevlags'        - Lags in ms (default: [4 20 40])
%     For both, 'surrogates' is recommended: their values without any temporal
%     structure beyond the spectrum are not exactly 0.5 and 0.
%
%   Attractor (delay-embedding clouds, as in Eagleman et al. 2018, 2019):
%     'attractordelays'  - Delays tau in ms (default: [4 25]). The figures show
%                          x(t), x(t+tau), x(t+2 tau) beside a surrogate with the
%                          same spectrum, for the signals with the lowest, median
%                          and highest ratio (plot_Attractor for any others). The
%                          value is the axis ratio of the covariance ellipsoid,
%                          which the power spectrum fixes (see compute_Attractor):
%                          a description of the spectrum, not evidence of chaos,
%                          and its surrogate test is not informative.
%
%   FracDim (box-counting) changes with the data length itself: compare it only
%   between signals of equal length.
%
%   Sampling rate:
%     'timebase'         - A rate in Hz (e.g. 256) at which tau, Higuchi's intervals
%                          and the multiscale scales are counted: at fs Hz each is
%                          multiplied by fs/timebase and rounded to whole samples
%                          (tau for SampEn, FuzzEn and mvFuzzEn only), so
%                          that data recorded at different rates are analysed over
%                          the same durations (default: [] = counted in samples).
%                          'timescales' takes precedence for the scales. ExSEnt and
%                          FracDim have no such parameter: resample the data to
%                          compare rates.
%                          For multiscale measures only the scales are counted at
%                          that rate (tau then counts coarse-grained samples, which
%                          already span the same time); with data below the
%                          timebase rate, mMSE can then include scale 1.
%                          Entropy and fractal values depend on the rate: ASCENT
%                          warns once per rate and session when the data are not
%                          at 256 Hz (except where 'timebase' or 'timescales' came
%                          close: MFE, CMFE, RCMFE with mean coarse-graining,
%                          RCmvMFE, mvFuzzEn and HigFracDim at 2 or 4 times the
%                          timebase rate, mMSE at 2 times),
%                          below 20 s of data, and for MSE and mMSE at
%                          scales whose coarse-grained series have fewer than 30^m
%                          samples (warning IDs 'ascent:samplingRate' and
%                          'ascent:shortData'). See the README, 'Sampling rate and
%                          data length'.
%
%   Multiscale measures (MSE, mMSE, MFE, RCMFE, RCmvMFE):
%     'coarsing'         - Coarse-graining method: 'mean', 'median', 'std', 'var' (default: 'mean')
%     'num_scales'       - Number of scale factors (default: 30)
%     'timescales'       - Time scales in seconds, in place of 'num_scales', e.g.
%                          (2:30)/256. Each is rounded to a whole number of samples
%                          at the dataset's rate (with a warning if that moves it by
%                          more than 5%), so that datasets recorded at different rates
%                          are coarse-grained over the same durations. The durations
%                          used are saved in .timescales.
%     'zNorm'            - Varying-tolerance rescaling across scales, integer 0-4
%                          (default: 0 = OFF, i.e. fixed tolerance / classic Costa)
%                            1 = std, 2 = var, 3 = mad(mean), 4 = mad(median)
%                          of each coarse-grained series. MSE, MFE, CMFE and
%                          RCMFE only; ignored by mMSE and RCmvMFE.
%     'filter_mode'      - Scale filtering (mMSE only, see compute_mMSE):
%                            'lowpass'    (default) low-pass at Nyquist/s, then
%                                         filt-skip (Kosciessa et al.'s low-pass version)
%                            'narrowband' band-pass [Nyquist/(s+1), Nyquist/s]
%                                         (a parallel tool in their paper: removes
%                                         slow, high-power activity from fine scales)
%                            'none'       Costa coarse-graining ('coarsing')
%     'FilterType'       - mMSE low-pass filter: 'fir' (default) or 'butter'
%                          (6th-order Butterworth as in Kosciessa et al.)
%     'StartPoints'      - mMSE filt-skip: 'pooled' (default, match counts summed
%                          over the s starting points) or 'average'
%     'scalefreq'        - Label scales with the frequencies they keep in the
%                          plots (default: true for mMSE low-pass/band-pass,
%                          false otherwise). With mean/median coarse-graining the
%                          labels are approximate (see the warning); SD/variance
%                          coarse-graining has no frequency mapping.
%     'TimeOnly'         - compute time-resolved mMSE only
%     'TimeWin'          - Window length for time-resolved mMSE (default: [])
%     'TimeStep'         - Step between time windows for time-resolved mMSE
%                           (default: []). Setting this value to TimeWin/2
%                           gives 50% overlap (default).
%
%   Fuzzy measures (FuzzEn, MFE, RCMFE, RCmvMFE):
%     'n'                - Fuzzy power (default: 2)
%     'kernel'           - Fuzzy kernel type: 'exponential' (default)
%     'blocksize'        - Block size for fuzzy computation (default: 256)
%
%   Aperiodic (passed automatically from GUI, or set individually):
%     'aperiodicmode'    - Aperiodic fit mode: 'fixed' (default) or 'knee'
%     'maxpeaks'         - Max number of spectral peaks to fit (default: 3)
%     'minpeakheight'    - Min peak height above aperiodic (default: 0.05)
%     'peakthreshold'    - Peak detection threshold in SDs (default: 2.0)
%     'peakwidthlimits'  - [min max] peak width in Hz (default: [1 12])
%     'correctaperiodic' - Save the corrected PSD: the PSD divided by the aperiodic
%                          background (a ratio, the lambda = 1 rule), logical
%                          (default: true). In knee mode the full Lorentzian model.
%     'alphaband'        - [fMin fMax] Hz for the saved alpha power (default: [8 13])
%     'apbackground'     - Background b under the alpha power and the corrected PSD:
%                          'specparam' (default: the aperiodic model of the fit
%                          above) or 'censored': a power law fitted over
%                          'bgfitrange' with 'bgcensor' left out, by Whittle
%                          deviance (see compute_CensoredFit). The exponent and
%                          offset saved and plotted always come from specparam.
%     'bgfitrange'       - [fMin fMax] Hz of the censored fit (default: [2 45]). The
%                          PSD is computed over this range too when it reaches
%                          beyond 'freqrange'; the saved PSD keeps 'freqrange'.
%     'bgcensor'         - [lo hi] Hz left out of the censored fit, one row per
%                          window (default: [6 16]; [6 25] also leaves out the
%                          alpha harmonic, as a check)
%     'timeresolved'     - Compute sliding-window aperiodic fit, logical (default: false)
%                          slidWinSec (2 s) and slidOverlap (.5 for 50%).
%                          expose via GUI or name-value pairs in a future version.
%
%   Spectral covariates (every measure except Aperiodic):
%     'spectralcovariates' - Also save, for the same signals, the aperiodic
%                          exponent and offset, the alpha power and the log power
%                          in five bands, using the aperiodic settings above,
%                          logical (default: true). Entropy depends on the power
%                          spectrum (slow, high-power activity such as alpha and
%                          the 1/f slope lowers it), so these let a group analysis
%                          test entropy with spectral power as a covariate
%                          (Kosciessa et al. 2020). Alpha and the aperiodic fit
%                          alone can leave much of the spectral share of an effect
%                          (theta and beta changes): the five bands control more.
%                          A covariate can also enlarge an effect (suppression):
%                          report the results with and without it. This adds
%                          the time of one Aperiodic fit to each call: set it to
%                          false in batch scripts that also run Aperiodic.
%                          With 'domain', 'ica', offset and alpha power depend on
%                          the arbitrary scale of each IC: compare them within an
%                          IC across conditions only, not across ICs or subjects.
%
%   Surrogate test (every measure except Aperiodic):
%     'surrogates'       - Number of spectrum-preserving surrogates to compute the
%                          measure on (default: 0 = off). Each surrogate keeps the
%                          power spectrum and destroys nonlinear structure, so a
%                          measure that differs from its surrogates reflects more
%                          than the spectrum (Kosciessa et al. 2020; Courtiol et
%                          al. 2016). Costs N times the measure; 19 or more give
%                          p-values down to .05.
%     'surrogatemethod'  - 'gaussphase' (default): each signal is rank-transformed
%                          to a Gaussian distribution, then phase-randomized with
%                          the same phases for all signals (keeps every spectrum
%                          and cross-spectrum). It tests the dynamics, not the
%                          amplitude distribution, and .original is then the
%                          measure of the transformed signal. 'phase': the same
%                          without the transform (a non-Gaussian amplitude
%                          distribution alone makes it reject). 'iaaft': keeps
%                          each signal's amplitude distribution but rejects too
%                          often. Sizes and power: see compute_surrogates.
%     'surrogatematchends' - Test on the segment, common to all signals, whose
%                          ends match (at most 10% cut), so that the Fourier
%                          surrogates do not add a jump; the measure is
%                          recomputed on that segment for the comparison
%                          (default: true; see surrogate_segment)
%     'surrogateseed'    - Seed of the surrogates (default: 1), for reproducibility
%
% EPOCHED DATA AND BOUNDARY EVENTS:
%   Epochs (and segments between boundary events) are not joined: entropy
%   templates, coarse-graining windows and mMSE filters stay within one epoch,
%   and the match counts of all epochs are pooled before the logarithm (Grandy
%   et al. 2016), giving one value per signal for the whole set of epochs. The
%   PSD averages the Welch windows that fit in an epoch (epochs shorter than
%   'winSec' are left out: with short epochs, set 'winSec' to the epoch length
%   or less, or there are no spectral covariates and Aperiodic stops), Higuchi
%   averages its curve lengths over epochs, and EnvDFA, Irreversibility and
%   Attractor never cross a limit. Surrogates are made from the joined epochs
%   (with a warning). To compare conditions or pre- and post-stimulus periods,
%   select those epochs or that time range (pop_selectevent, pop_select) and run
%   the measure on each.
%   ExSEnt, FracDim, mvFuzzEn, RCmvMFE, the time-resolved mMSE and the
%   sliding-window aperiodic fit still join them (with a warning). Short
%   epochs limit the coarse scales: each epoch of n samples gives n/s points
%   at scale s.
%
% OUTPUTS:
%   Below, "signals" are scalp channels, or ICs when domain = 'ica'.
%
%   EEG.ascent.(measure).data               - computed measure [signals x scales]
%   EEG.ascent.(measure).domain             - 'channel' or 'ica'
%   EEG.ascent.(measure).electrode_labels   - signal labels ('IC1'.. in ICA mode)
%   EEG.ascent.(measure).electrode_locations- scalp channels (the ones ICs project onto)
%   EEG.ascent.(measure).icawinv            - mixing matrix        (ICA mode only)
%   EEG.ascent.(measure).icachansind        - channels ICA ran on  (ICA mode only)
%   EEG.ascent.(measure).ic_info            - per IC: ICLabel class, dipole RV, MNI
%                                             position, inside brain, AAL region and
%                                             lobe (ICA mode, with ICLabel or DIPFIT;
%                                             see ascent_ic_info)
%   EEG.ascent.(measure).scales             - scale vector (multiscale only)
%   EEG.ascent.(measure).covariates         - spectral covariates of the same signals
%                                             ('spectralcovariates'), [signals x 1] each:
%       .exponent, .offset  aperiodic fit (fixed or knee mode)
%       .alpha_raw          total power in .alphaBand, µV²/Hz (includes the 1/f)
%       .alpha_osc          alpha power minus the fitted aperiodic power (subtraction),
%                           µV²/Hz; can be <= 0
%       .alpha_bg           fitted aperiodic power in .alphaBand, µV²/Hz. Dividing
%                           by it (alpha_div below) can give effects of the opposite
%                           sign to alpha_osc. log10(alpha_raw) and log10(alpha_bg)
%                           together control alpha under either rule.
%       .alpha_div          alpha_osc ./ alpha_bg: periodic power under the division
%                           rule (lambda = 1), dimensionless. alpha_bg, alpha_osc and
%                           alpha_div follow 'apbackground'.
%       .bandpower_log      log10 mean power in .bands [signals x 5]: delta, theta,
%                           alpha (same bins as alpha_raw), beta, gamma (to the top
%                           of 'freqrange'; NaN if that is 30 Hz or less)
%       .bands, .bandNames  band edges (Hz) and names
%       .alpha_peak_freq    frequency of the largest fitted peak in .alphaBand (Hz;
%                           NaN when no peak was fitted there)
%       .r2                 aperiodic fit R² (screen poor fits before using them)
%   EEG.ascent.(measure).surrogates         - surrogate test ('surrogates' > 0), same size
%                                             as .data (fields per output for ExSEnt,
%                                             EnvDFA and Irreversibility):
%       .original           the measure on the signal tested: the segment
%                           (.samples), rank-transformed for 'gaussphase'
%       .mean, .sd          the measure over the surrogates
%       .diff               original minus surrogate mean
%       .z                  diff / (sd * sqrt(1 + 1/N)): about t with N-1 df under the null
%       .p                  two-sided rank p: rank of the original's distance from the
%                           mean of all N+1 values (exact under the null, at least 1/(N+1))
%       .values             the measure on each surrogate (last dimension)
%   EEG.ascent.EnvDFA.data.exponent         - DFA exponent of the envelope [signals x bands]
%   EEG.ascent.EnvDFA.data.cv               - SD/mean of the envelope [signals x bands]
%   EEG.ascent.EnvDFA.info                  - bands, fluctuation curves, range fitted, R²
%                                             and band power (see compute_EnvDFA)
%   EEG.ascent.Irreversibility.data.ordinal - ordinal-pattern distance [signals x lags]
%   EEG.ascent.Irreversibility.data.moment  - skewness of the increments [signals x lags]
%   EEG.ascent.Irreversibility.info         - lags used (see compute_Irreversibility)
%   EEG.ascent.Attractor.data.ratio         - axis ratio of the cloud [signals x delays]
%   EEG.ascent.Attractor.info               - delays used, axis variances (see compute_Attractor)
%   EEG.ascent.Aperiodic.data.exponent     - aperiodic exponent [signals x 1]
%   EEG.ascent.Aperiodic.data.offset        - aperiodic offset [signals x 1]
%   EEG.ascent.Aperiodic.data.psd           - raw PSD [signals x freqs]
%   EEG.ascent.Aperiodic.data.freqs         - frequency vector
%   EEG.ascent.Aperiodic.data.psd_corrected - aperiodic-corrected PSD (if requested).
%                                             RATIO to the background model
%                                             (dimensionless): the division rule
%                                             (lambda = 1), same background as alpha_bg
%   EEG.ascent.Aperiodic.data.alpha_raw     - total alpha power [signals x 1], µV²/Hz
%                                             (includes the aperiodic background)
%   EEG.ascent.Aperiodic.data.alpha_bg      - background b: fitted 1/f power in the
%                                             alpha band [signals x 1], µV²/Hz, from
%                                             the specparam model (knee mode: the
%                                             Lorentzian) or the censored fit
%                                             ('apbackground')
%   EEG.ascent.Aperiodic.data.alpha_osc     - periodic alpha power under the
%                                             subtraction rule (lambda = 0):
%                                             a = alpha_raw - alpha_bg, µV²/Hz. Can
%                                             be <= 0: never take its log there
%   EEG.ascent.Aperiodic.data.alpha_div     - periodic alpha power under the
%                                             division rule (lambda = 1): a ./ b,
%                                             dimensionless. Group effects on ln a and
%                                             on ln(a/b) can have opposite signs: see
%                                             ascent_lambda_curve
%   EEG.ascent.Aperiodic.data.alpha_nonpos  - share of signals with a <= 0 (scalar)
%   EEG.ascent.Aperiodic.data.bg_exponent   - exponent and offset of the censored
%   EEG.ascent.Aperiodic.data.bg_offset       background ('censored' only)
%   EEG.ascent.Aperiodic.params.alphaRules  - which rule each output follows
%   On ICs, a and b share each IC's arbitrary scale: a/b and the crossover of
%   ascent_lambda_curve are comparable across ICs, absolute a within an IC only.
%   EEG.ascent.Aperiodic.data.exp_slid      - time-resolved exponent [channels x times]
%   EEG.ascent.Aperiodic.data.off_slid      - time-resolved offset   [channels x times]
%   EEG.ascent.Aperiodic.data.times_slid    - window centre times (s) [1 x times]
%   EEG.ascent.Aperiodic.data.freqs_slid    - frequency vector for sliding PSD
%   EEG.ascent.Aperiodic.data.psd_slid      - sliding PSD [channels x freqs x times]
%   EEG.ascent.Aperiodic.data.psd_corr_slid - sliding corrected PSD (if requested)
%
% REFERENCES:
%   Sample entropy:
%       Richman, J. S., & Moorman, J. R. (2000). Physiological time-series analysis using
%       approximate entropy and sample entropy. Am J Physiol Heart Circ Physiol, 278,
%       H2039-H2049.
%   Entropy of epoched data (counts pooled over epochs):
%       Grandy, T. H., Garrett, D. D., Schmiedek, F., & Werkle-Bergner, M. (2016). On the
%       estimation of brain signal entropy from sparse neuroimaging data. Sci Rep, 6, 23073.
%   Fuzzy entropy:
%       Chen, W., Zhuang, J., Yu, W., & Wang, Z. (2009). Measuring complexity using
%       FuzzyEn, ApEn, and SampEn. Med Eng Phys, 31, 61-68.
%   ExSEnt:
%       Kamali, S., Baroni, F., & Varona, P. (2026). ExSEnt: Extrema-segmented entropy
%       analysis of time series. Nonlinear Dyn, 114, 980.
%   Fractal dimension (box-counting):
%       Esteller, R., Vachtsevanos, G., Echauz, J., & Litt, B. (2001). A comparison of
%       waveform fractal dimension algorithms. IEEE Trans Circuits Syst I, 48, 177-183.
%   Higuchi fractal dimension:
%       Higuchi, T. (1988). Approach to an irregular time series on the basis of the
%       fractal theory. Physica D, 31, 277-283.
%   Envelope DFA:
%       Linkenkaer-Hansen, K., Nikouline, V. V., Palva, J. M., & Ilmoniemi, R. J. (2001).
%       Long-range temporal correlations and scaling behavior in human brain
%       oscillations. J Neurosci, 21, 1370-1377.
%       Hardstone, R., Poil, S.-S., Schiavone, G., et al. (2012). Detrended fluctuation
%       analysis: a scale-free view on neuronal oscillations. Front Physiol, 3, 450.
%   Time irreversibility:
%       Zanin, M., Guntekin, B., Akturk, T., Hanoglu, L., & Papo, D. (2020). Time
%       irreversibility of resting-state activity in the healthy brain and pathology.
%       Front Physiol, 10, 1619.
%   Delay embedding (Attractor):
%       Eagleman, S. L., Chander, D., Reynolds, C., Ouellette, N. T., & MacIver, M. B.
%       (2019). Nonlinear dynamics captures brain states at different levels of
%       consciousness in patients anesthetized with propofol. PLoS ONE, 14(10), e0223921.
%   Multiscale entropy (MSE):
%       Costa, M., Goldberger, A. L., & Peng, C.-K. (2002). Multiscale entropy analysis
%       of complex physiologic time series. Phys Rev Lett, 89, 068102.
%       Costa, M. D., & Goldberger, A. L. (2015). Generalized multiscale entropy
%       analysis: Application to quantifying the complex volatility of human heartbeat
%       time series. Entropy, 17, 1197-1203.
%   Modified MSE (mMSE):
%       Kosciessa, J. Q., Kloosterman, N. A., & Garrett, D. D. (2020). Standard
%       multiscale entropy reflects neural dynamics at mismatched temporal scales: What's
%       signal irregularity got to do with it? PLoS Comput Biol, 16, e1007885.
%       Kloosterman, N. A., Kosciessa, J. Q., Lindenberger, U., Fahrenfort, J. J., &
%       Garrett, D. D. (2020). Boosts in brain signal variability track liberal shifts in
%       decision bias. eLife, 9, e54201.
%   MFE, CMFE, RCMFE:
%       Wu, S.-D., Wu, C.-W., Lin, S.-G., Wang, C.-C., & Lee, K.-Y. (2013). Time series
%       analysis using composite multiscale entropy. Entropy, 15, 1069-1084.
%       Azami, H., Fernandez, A., & Escudero, J. (2017). Refined multiscale fuzzy entropy
%       based on standard deviation for biomedical signal analysis. Med Biol Eng Comput,
%       55, 2037-2052.
%       Azami, H., & Escudero, J. (2018). Coarse-graining approaches in univariate
%       multiscale sample and dispersion entropy. Entropy, 20, 138.
%   mvFuzzEn, RCmvMFE:
%       Ahmed, M. U., & Mandic, D. P. (2011). Multivariate multiscale entropy: A tool for
%       complexity analysis of multichannel data. Phys Rev E, 84, 061918.
%       Azami, H., Smith, K., & Escudero, J. (2016). MEMD-enhanced multivariate fuzzy
%       entropy for the evaluation of complexity in biomedical signals. Proc IEEE EMBC
%       2016, 3761-3764.
%       Azami, H., & Escudero, J. (2017). Refined composite multivariate generalized
%       multiscale fuzzy entropy: A tool for complexity analysis of multichannel signals.
%       Physica A, 465, 261-276.
%   Aperiodic (specparam) and time-resolved (SPRiNT):
%       Donoghue, T., Haller, M., Peterson, E. J., et al. (2020). Parameterizing neural
%       power spectra into periodic and aperiodic components. Nat Neurosci, 23,
%       1655-1665.
%       Wilson, L. E., da Silva Castanheira, J., & Baillet, S. (2022). Time-resolved
%       parameterization of aperiodic and periodic brain activity. eLife, 11, e77348.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

com    = '';
tstart = tic;

% Add path to subfolders
plugin_path = fileparts(which('eegplugin_ascent.m'));
addpath(fullfile(plugin_path, 'functions'));

% ----------------------------
% Input checks
% ----------------------------
if nargin < 1, help ascent_compute; return; end
% With no name-value pairs the GUI opens, and it can load a dataset (or the
% sample dataset) when none is loaded, so the dataset is checked after it
guiMode = isempty(varargin) || (numel(varargin) == 1 && isempty(varargin{1}));
if ~guiMode, hasLocs = check_dataset(EEG); end

% ----------------------------
% Get and validate all parameters
% ----------------------------
[p, EEGin] = ascent_get_params(EEG, varargin{:});
if isempty(p)
    disp('User abort.');
    return          % the dataset passed in, not one loaded in the window
end
EEG = EEGin;
if guiMode, hasLocs = check_dataset(EEG); end

% Unpack struct into local variables for readability below
measure          = p.measure;
chanlist         = p.chanlist;
tau              = p.tau;
m                = p.m;
r                = p.r;
vis              = p.vis;   % without locations, bar charts replace the scalp maps
parallel         = p.parallel;
progress         = p.progress;
coarsing         = p.coarsing;
num_scales       = p.num_scales;
IncludeScale1    = p.IncludeScale1;
kmax             = p.kmax;
zNorm            = p.zNorm;
filter_mode      = p.filter_mode;
FilterType       = p.FilterType;
StartPoints      = p.StartPoints;
scaleFreq        = p.scaleFreq;
spectralCovariates = p.spectralCovariates;
TimeWin          = p.TimeWin;
TimeStep         = p.TimeStep;
TimeOnly         = p.TimeOnly;
n                = p.n;
kernel_meth      = p.kernel_meth;
blocksize        = p.blocksize;
freqRange        = p.freqRange;
winSec           = p.winSec;
psdOverlap       = p.psdOverlap;
windowType       = p.windowType;
aperiodicMode    = p.aperiodicMode;
fitFreqRange     = p.fitFreqRange;
maxPeaks         = p.maxPeaks;
minPeakHeight    = p.minPeakHeight;
peakThreshold    = p.peakThreshold;
peakWidthLimits  = p.peakWidthLimits;
correctAperiodic = p.correctAperiodic;
alphaBand        = p.alphaBand;
timeResolved     = p.timeResolved;
domain           = p.domain;
slidWinSec       = p.slidWinSec;
slidOverlap      = p.slidOverlap;
slidNAvg         = p.slidNAvg;
slidPeakWidthLimits = p.slidPeakWidthLimits;

% ----------------------------
% Data domain validation (ICA)
% ----------------------------
% Done before any heavy lifting so a missing/inconsistent decomposition fails
% immediately with an actionable message rather than deep inside a measure.
isICA       = strcmpi(domain, 'ica');
icawinv     = [];
icachansind = [];
if isICA
    if isempty(EEG.icaweights) || isempty(EEG.icasphere)
        error(['ascent_compute: domain = ''ica'' requires an ICA decomposition, but ' ...
               'EEG.icaweights/EEG.icasphere are empty. Run ICA first ' ...
               '(e.g. EEG = pop_runica(EEG, ''icatype'', ''picard'')).']);
    end
    if isempty(EEG.icawinv)
        error('ascent_compute: EEG.icawinv is empty; cannot back-project ICs to the scalp.');
    end

    % Channels the decomposition was actually run on. EEGLAB allows ICA on a
    % subset, in which case icawinv rows map to these channels only -- never to
    % the full EEG.chanlocs.
    icachansind = EEG.icachansind;
    if isempty(icachansind), icachansind = 1:EEG.nbchan; end

    if size(EEG.icawinv,1) ~= numel(icachansind)
        error(['ascent_compute: EEG.icawinv has %d rows but ICA was run on %d channels. ' ...
               'The decomposition looks inconsistent with EEG.icachansind.'], ...
              size(EEG.icawinv,1), numel(icachansind));
    end

    % icaact is often not saved to disk to keep .set files small
    if isempty(EEG.icaact)
        disp('EEG.icaact is empty: reconstructing IC activations.');
        try
            EEG.icaact = eeg_getica(EEG);
        catch
            EEG.icaact = EEG.icaweights * EEG.icasphere * EEG.data(icachansind,:);
        end
    end
    icawinv = EEG.icawinv;
end

% ----------------------------
% Parpool management
% ----------------------------
hasPCT = has_parallel();   % optional: installed and licensed
if parallel && ~hasPCT
    disp('Parallel Computing Toolbox not found: running serially.');
    parallel = false;
    p.parallel = false;
end
if hasPCT
    pool = gcp('nocreate');   % not 'p': p.save is read at the end
    if parallel
        if isempty(pool)
            disp('Launching parallel pool...');
            parpool;
        end
    else
        if ~isempty(pool)
            disp('Shutting down parallel pool (parallel computing OFF).');
            delete(pool);
        end
    end
end

% ----------------------------
% Signal selection
% ----------------------------
% Extract data up front - avoids struct broadcast overhead in parfor.
% Note: from here on nChan counts *signals*, i.e. ICs when domain = 'ica'.
% chanlocs always describes scalp channels: in ICA mode it is the set the
% decomposition was run on, and is what icawinv back-projects onto.
fs = EEG.srate;
if isICA
    if numel(chanlist) < EEG.nbchan
        warning(['ascent_compute: channel selection is ignored when domain = ''ica''; ' ...
                 'using all %d ICs.'], size(EEG.icaact,1));
    end
    data       = EEG.icaact(:,:);          % flatten epochs, as in channel mode
    nChan      = size(data, 1);
    chanLabels = arrayfun(@(k) sprintf('IC%d',k), 1:nChan, 'UniformOutput', false);
    chanlocs   = EEG.chanlocs(icachansind);
    chanIdx    = [];
else
    % In the order the user gave; a misspelled label is an error, not a
    % smaller selection
    allLabels = {EEG.chanlocs.labels};
    want = clean_labels(chanlist);
    if isempty(want) || isequal(want(:), allLabels(:))
        chanIdx = 1:EEG.nbchan;
    else
        [found, chanIdx] = ismember(lower(want), lower(allLabels));
        if ~all(found)
            error('ascent_compute: channel(s) not found: %s.', strjoin(want(~found), ', '));
        end
    end
    data       = EEG.data(chanIdx, :);
    nChan      = size(data, 1);
    chanLabels = {EEG.chanlocs(chanIdx).labels};
    chanlocs   = EEG.chanlocs(chanIdx);
end

% Discontinuities (epochs, boundary events): most measures do not cross them.
% Entropy pools its match counts over the segments (templates, coarse-graining
% windows and mMSE filters stay within one; Grandy et al. 2016), the PSD
% averages the Welch windows that fit in a segment, Higuchi averages L(k) over
% segments. ExSEnt, FracDim and the multivariate measures still join them.
segBreaks   = segment_starts(EEG);
keepsBreaks = ~any(strcmpi(measure, {'exsent','fracdim','mvfuzzen','rcmvmfe'}));
breaks = [];
if keepsBreaks, breaks = segBreaks; end
if ~isempty(segBreaks)
    if EEG.trials > 1, what = sprintf('%d epochs', EEG.trials);
    else, what = sprintf('%d continuous segments (boundary events)', numel(segBreaks)+1);
    end
    if keepsBreaks
        fprintf('ascent_compute: %s; %s does not cross their limits.\n', what, measure);
        if strcmpi(measure, 'mmse') && ~isempty(TimeWin)
            warning(['ascent_compute: the time-resolved mMSE (TimeWin) runs over the joined ' ...
                '%s; the whole-recording value does not cross their limits.'], what);
        end
        if strcmpi(measure, 'aperiodic') && timeResolved
            warning('ascent_compute: the sliding-window aperiodic fit runs over the joined %s.', what);
        end
    else
        warning(['ascent_compute: %s are joined into one continuous signal for %s ' ...
            '(the spectral covariates do not cross them).'], what, measure);
    end
end

% Preallocate
isMultiscale = contains(lower(measure), {'mse','mmse','mfe','cmfe','rcmfe','rcmvmfe'});
if isMultiscale
    entropy = nan(nChan, num_scales);
else
    entropy = nan(nChan, 1);
end
scales = {};
scaleList = [];   % [] = scales from num_scales
if isMultiscale && ~isempty(p.timescales)
    scaleList = time_to_scales(p.timescales, fs, true);
end
if ~isMultiscale && ~isempty(p.timescales)
    warning('ascent_compute: ''timescales'' applies to the multiscale measures only; ignored for %s.', measure);
end
if isMultiscale && ~isempty(p.timescales) && IncludeScale1
    warning('ascent_compute: ''IncludeScale1'' is ignored when ''timescales'' are given (list scale 1 among them).');
end
% 'timebase': lags, Higuchi intervals and scales counted as at that rate
higK = [];        % [] = 1:kmax
if ~isempty(p.timebase)
    q = fs / p.timebase;
    if any(strcmpi(measure, {'sampen','fuzzen','mvfuzzen'}))
        tq  = tau * q;
        tau = max(1, round(tq));
        if any(abs(tau - tq) ./ tq > .05)
            warning('ascent_compute: at %g Hz, tau = %s samples is %s ms (%s ms at %g Hz).', ...
                fs, mat2str(tau), mat2str(round(1000 * tau / fs, 3, 'significant')), ...
                mat2str(round(1000 * tq / fs, 3, 'significant')), p.timebase);
        end
    elseif strcmpi(measure, 'higfracdim')
        kq   = (1:kmax) * q;
        higK = unique(max(1, round(kq)));
        if numel(higK) < kmax
            warning('ascent_compute: at %g Hz, Higuchi intervals 1-%d at %g Hz round to %d distinct intervals.', ...
                fs, kmax, p.timebase, numel(higK));
        end
    elseif isMultiscale && isempty(p.timescales)
        spread = ~isempty(coarsing) && any(strcmpi(coarsing, {'std','sd','standard deviation','var','variance'}));
        if strcmpi(measure, 'rcmvmfe') && ~spread, base = 1:num_scales;
        elseif IncludeScale1 && ~spread && ~strcmpi(measure, 'mmse'), base = 1:num_scales;
        else, base = 2:num_scales;
        end
        scaleList = time_to_scales(base / p.timebase, fs, false);
    elseif any(strcmpi(measure, {'envdfa','irreversibility','attractor'}))
        warning('ascent_compute: the settings of %s are already in Hz, s or ms: ''timebase'' changes nothing.', measure);
    elseif any(strcmpi(measure, {'exsent','fracdim'}))
        warning(['ascent_compute: %s has no lag, interval or scale to count in time, so ''timebase'' ' ...
            'changes nothing. Resample the data to compare rates.'], measure);
    end
end

% Sampling rate and data length: values depend on both (see the README,
% 'Sampling rate and data length')
% 'timebase' and 'timescales' silence the rate warning only where they came
% close to the reference rate in the study: MFE, CMFE, RCMFE with mean
% coarse-graining, RCmvMFE, mvFuzzEn and HigFracDim at 2 or 4 times that rate,
% mMSE at 2 times ('timescales' is ignored by the single-scale measures)
spreadCG = ~isempty(coarsing) && any(strcmpi(coarsing, {'std','sd','standard deviation','var','variance'}));
inTime = false;
useTime = ~isempty(p.timebase) || (isMultiscale && ~isempty(p.timescales));
if useTime
    if isempty(p.timebase), ref = 256; else, ref = p.timebase; end
    q = fs / ref;
    okRatio = abs(q - round(q)) < 1e-9 && any(round(q) == [2 4]);
    if strcmpi(measure, 'mmse')
        inTime = abs(q - 2) < 1e-9;
    elseif any(strcmpi(measure, {'mfe','cmfe','rcmvmfe','mvfuzzen','higfracdim'})) || ...
            (strcmpi(measure, 'rcmfe') && ~spreadCG)
        inTime = okRatio;
    end
end
% First scale computed by default (MSE starts at scale 1 only with
% IncludeScale1 and mean coarse-graining; mMSE always at 2)
s1 = 2;
if strcmpi(measure, 'mse') && IncludeScale1 && ~spreadCG, s1 = 1; end
check_rate_and_length(measure, fs, size(data, 2), inTime, isMultiscale, scaleList, ...
    s1:num_scales, m, TimeOnly);

% ----------------------------
% Compute
% ----------------------------
switch lower(measure)

    case 'sampen'
        % Sample Entropy - Richman & Moorman (2000)
        entropy = compute_SampEn(data, 'm', m, 'tau', tau, 'r', r, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'fuzzen'
        % Fuzzy Entropy - Chen et al. (2009)
        entropy = compute_FuzzEn(data, 'm', m, 'tau', tau, 'n', n, 'r', r, ...
            'Kernel', kernel_meth, 'Mode', p.fuzzy_mode, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'exsent'
        % Extrema-Segmented Entropy
        [HD, HA, HDA, ~] = compute_ExSEnt(data, 'm', m, 'r', r, ...
            'lambda', 0.001, 'Plot', false, ...
            'Parallel', parallel, 'Progress', progress);

    case 'mvfuzzen'
        % Multivariate Fuzzy Entropy
        [entropy, ~, ~] = compute_mvFuzzEn(data, 'm', m, 'tau', tau, 'n', n, 'r', r, ...
            'Kernel', kernel_meth, 'BlockSize', blocksize, ...
            'Parallel', parallel, 'Progress', progress);

    case 'fracdim'
        % Box-counting Fractal Dimension - Esteller et al. (2001)
        [entropy, ~, ~] = compute_FracDim(data, ...
            'RejectBursts', true, 'WinFrac', 0.02, 'ZThresh', 6, ...
            'RobustFit', 'theilsen', 'ScaleTrimIQR', true, ...
            'Parallel', parallel, 'Progress', progress);

    case 'higfracdim'
        % Higuchi Fractal Dimension - Higuchi (1988)
        kArgs = {'Kmax', kmax};
        if ~isempty(higK), kArgs = [kArgs, {'K', higK}]; end
        [entropy, SD, info] = compute_HigFracDim(data, kArgs{:}, ...
            'RobustFit', 'theilsen', 'MinScales', 4, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'envdfa'
        % DFA of band-limited amplitude envelopes - Linkenkaer-Hansen et al. (2001)
        [dfaExp, dfaCV, info] = compute_EnvDFA(data, fs, 'Bands', p.dfaBands, ...
            'FitRange', p.dfaFitRange, 'Breaks', breaks, 'Progress', progress);

    case 'irreversibility'
        % Time irreversibility (ordinal patterns and increment skewness)
        [irrOrd, irrMom, info] = compute_Irreversibility(data, fs, 'Lags', p.irrevLags, ...
            'Breaks', breaks, 'Progress', progress);

    case 'attractor'
        % Delay-embedding cloud: axis ratio of its covariance ellipsoid
        [attRatio, info] = compute_Attractor(data, fs, 'Delays', p.attractorDelays, ...
            'Breaks', breaks, 'Progress', progress);

    case 'aperiodic'
        % Aperiodic (1/f) exponent and offset - Donoghue et al. (2020)

        % Step 1: Welch PSD (linear, µV²/Hz). The censored background has its own
        % fit range ('bgfitrange'), which can reach beyond 'freqrange': the PSD is
        % computed over both, and everything else keeps 'freqrange' (same bins).
        [psd, freqs] = compute_psd(data, fs, ...
            'freqRange', psd_range(p, fs), ...
            'winSec',    winSec,      ...
            'overlap',   psdOverlap,  ...
            'window',    windowType,  ...
            'detrend',   true,        ...
            'Breaks',    breaks,      ...
            'Parallel',  parallel,    ...
            'Progress',  progress);
        wfreqs = freqs; wpsd = psd;
        inRange = freqs >= freqRange(1) & freqs <= freqRange(2);
        freqs = freqs(inRange); psd = psd(:, inRange);

        % Step 2: Fit aperiodic model
        [exponent, offset, info] = compute_AperiodicFit(freqs, psd, ...
            'FreqRange',       fitFreqRange,    ...
            'AperiodicMode',   aperiodicMode,   ...
            'MaxPeaks',        maxPeaks,        ...
            'MinPeakHeight',   minPeakHeight,   ...
            'PeakThreshold',   peakThreshold,   ...
            'PeakWidthLimits', peakWidthLimits, ...
            'Parallel',        parallel,        ...
            'Progress',        progress);

        % Step 3: aperiodic model, band power, and corrected PSD (all modes)
        % Two different quantities, deliberately kept apart:
        %   psd_corrected - RATIO to the fit (dimensionless, ~1 where the fit is good)
        %   alpha_osc     - absolute oscillatory power in uV^2/Hz (alpha_raw minus fit)
        % They are not on a common scale; do not plot them against each other.
        % Knee mode uses the full Lorentzian model (offset - log10(knee+f^exp)),
        % matching upstream specparam/FOOOF, whose flattened spectrum is
        % computed on every fit regardless of aperiodic mode.
        % The background (ap_model) is the specparam model or, with 'apbackground'
        % 'censored', the censored power law (alpha_rules, below).
        knee_vec = [];
        if strcmpi(aperiodicMode, 'knee')
            knee_vec = cellfun(@(k) k(2), info.knee);   % knee is param 2 in knee mode
        end
        nb = alpha_rules(freqs, psd, wfreqs, wpsd, p, exponent, offset, knee_vec);
        alpha_raw = nb.raw; alpha_osc = nb.osc; ap_model = nb.model;

        % A flat channel has no spectrum to fit (rounding gave it an exponent of 0)
        dead = ~(max(data, [], 2) > min(data, [], 2));
        exponent(dead) = NaN; offset(dead) = NaN; alpha_raw(dead) = NaN; alpha_osc(dead) = NaN;
        nb.div(dead) = NaN;
        if isfield(nb, 'bg_exponent'), nb.bg_exponent(dead) = NaN; nb.bg_offset(dead) = NaN; end
        alpha_nonpos = mean(alpha_osc(~dead) <= 0);
        fprintf(['Alpha (%g-%g Hz) above the %s background: a <= 0 in %d of %d signals ' ...
            '(%.0f%%), left out of any log.\n'], alphaBand, nb.label, ...
            sum(alpha_osc(~dead) <= 0), sum(~dead), 100 * alpha_nonpos);

        psd_corrected = [];   % stays empty when correction is off
        if correctAperiodic
            psd_corrected = psd ./ ap_model;   % ratio to the background model
            disp('Corrected PSD: the PSD divided by the aperiodic background (ratio, lambda = 1).');
        end

        % Step 4 (optional): sliding-window (time-resolved) aperiodic fit.
        if timeResolved
                [exp_slid, off_slid, times_slid, freqs_slid, psd_slid, psd_corr_slid, fiterr_slid, peaks_slid] = ...
                    compute_AperiodicFit_sliding(data, fs, ...
                    'freqRange',        freqRange,        ...
                    'aperiodicMode',    aperiodicMode,    ...
                    'maxPeaks',         maxPeaks,         ...
                    'minPeakHeight',    minPeakHeight,    ...
                    'peakThreshold',    peakThreshold,    ...
                    'peakWidthLimits',  slidPeakWidthLimits,  ...
                    'correctAperiodic', correctAperiodic, ...
                    'winSec',           slidWinSec,       ...
                    'winOverlap',       slidOverlap,      ...
                    'nAvg',             slidNAvg,         ...
                    'Parallel',         parallel,         ...
                    'Progress',         progress);
        end

    case 'mse'
        % % Multiscale Entropy - Costa et al. (2002)
        % entropy = nan(nChan, num_scales);
        % for iChan = 1:EEG.nbchan
        %     for iScale = 1:num_scales
        %         entropy(iChan,iScale) = compute_mse_costa(zscore(EEG.data(iChan,:)), m, r, tau, coarsing);
        %     end
        % end
        % scales = 1:num_scales;

        % Ascent improved MSE (BUG???)
        [entropy, scales] = compute_MSE(data, 'm', m, 'tau', tau, 'r', r, ...
            'coarsing', coarsing, 'num_scales', num_scales, 'scales', scaleList, 'zNorm', zNorm, ...
            'IncludeScale1', IncludeScale1, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'mmse'
        % Modified MSE - Kosciessa et al. (2020)
        [entropy, scales, info] = compute_mMSE(data, 'Fs', fs, ...
            'm', m, 'tau', tau, 'r', r, 'num_scales', num_scales, 'scales', scaleList, 'coarsing', coarsing, ...
            'filter_mode', filter_mode, 'FilterType', FilterType, 'StartPoints', StartPoints, ...
            'TimeWin', TimeWin, 'TimeStep', TimeStep, 'TimeOnly', TimeOnly, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'mfe'
        % Multiscale Fuzzy Entropy - Azami & Escudero (2016)
        [entropy, scales] = compute_MFE(data, 'm', m, ...
            'tau', tau, 'r', r, 'n', n, 'Kernel', kernel_meth, 'Mode', p.fuzzy_mode, ...
            'coarsing', coarsing, 'num_scales', num_scales, 'scales', scaleList, ...
            'zNorm', zNorm, 'IncludeScale1', IncludeScale1, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'cmfe'
        % Composite Multiscale Fuzzy Entropy (CMFE) - Azami & Escudero (2016)
        [entropy, scales] = compute_CMFE(data, 'm', m, 'tau', tau, ...
            'r', r, 'n', n, 'Mode', p.fuzzy_mode, 'coarsing', coarsing, 'num_scales', num_scales, 'scales', scaleList, ...
            'zNorm', zNorm, 'IncludeScale1', IncludeScale1, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'rcmfe'
        % Refined Composite Multiscale Fuzzy Entropy (RCMFE) - Azami & Escudero (2016)
        [entropy, scales] = compute_RCMFE(data, 'm', m, 'tau', tau, ...
            'r', r, 'n', n, 'coarsing', coarsing, 'num_scales', num_scales, 'scales', scaleList, ...
            'zNorm', zNorm, 'IncludeScale1', IncludeScale1, 'Breaks', breaks, ...
            'Parallel', parallel, 'Progress', progress);

    case 'rcmvmfe'
        % Refined Composite Multivariate Multiscale Fuzzy Entropy
        [entropy, scales] = compute_RCmvMFE(data, 'm', m, 'tau', tau, 'r', r, 'n', n, ...
            'coarsing', coarsing, 'num_scales', num_scales, 'scales', scaleList, ...
            'Parallel', parallel, 'Progress', progress);

    otherwise
        error('Unknown measure: %s. See help ascent_compute for valid options.', measure);
end

% ----------------------------
% Spectral covariates of the same signals
% ----------------------------
covariates = [];
if spectralCovariates && ~strcmpi(measure, 'aperiodic')
    if progress, disp('Spectral covariates: aperiodic fit, alpha and band power of the same signals.'); end
    try   % e.g. a signal shorter than the Welch window: the measure is kept
        covariates = spectral_covariates(data, fs, p, segBreaks);
    catch ME
        warning('ascent_compute: no spectral covariates (%s); the results are kept.', ME.message);
    end
end


% ----------------------------
% Store outputs in EEG structure
% ----------------------------
EEG.ascent.(measure) = struct();   % nothing left from an earlier run of this measure
switch lower(measure)
    case 'exsent'
        EEG.ascent.(measure).data.HD  = HD;
        EEG.ascent.(measure).data.HA  = HA;
        EEG.ascent.(measure).data.HDA = HDA;
    case 'envdfa'
        EEG.ascent.(measure).data.exponent = dfaExp;
        EEG.ascent.(measure).data.cv       = dfaCV;
    case 'irreversibility'
        EEG.ascent.(measure).data.ordinal = irrOrd;
        EEG.ascent.(measure).data.moment  = irrMom;
    case 'attractor'
        EEG.ascent.(measure).data.ratio = attRatio;
    case 'aperiodic'
        EEG.ascent.(measure).data.exponent  = exponent;
        EEG.ascent.(measure).data.offset    = offset;
        EEG.ascent.(measure).data.psd       = psd;
        EEG.ascent.(measure).data.freqs     = freqs;
        % Band power saved so the figures plot what was computed, not their own
        % re-derivation. alpha_raw is total power (uV^2/Hz, includes the 1/f);
        % alpha_osc is the part above the fit (same unit, both modes).
        EEG.ascent.(measure).data.alpha_raw = alpha_raw;
        EEG.ascent.(measure).data.alpha_osc = alpha_osc;
        % Background b in the band and the periodic power under each rule:
        % alpha_osc = raw - b (lambda = 0, uV^2/Hz), alpha_div = alpha_osc ./ b
        % (lambda = 1). The two can give group effects of opposite sign.
        EEG.ascent.(measure).data.alpha_bg  = alpha_raw - alpha_osc;
        EEG.ascent.(measure).data.alpha_div = nb.div;
        EEG.ascent.(measure).data.alpha_nonpos = alpha_nonpos;
        if isfield(nb, 'bg_exponent')
            EEG.ascent.(measure).data.bg_exponent = nb.bg_exponent;
            EEG.ascent.(measure).data.bg_offset   = nb.bg_offset;
        end
        EEG.ascent.(measure).params.alphaBand = alphaBand;
        EEG.ascent.(measure).params.alphaRules = struct( ...
            'alpha_osc', 'lambda = 0 (subtraction): alpha_raw - alpha_bg, uV^2/Hz', ...
            'alpha_div', 'lambda = 1 (division): alpha_osc ./ alpha_bg', ...
            'psd_corrected', 'lambda = 1 (division): psd ./ background model');
        EEG.ascent.(measure).params.apBackground = p.apBackground;
        if strcmpi(p.apBackground, 'censored')
            EEG.ascent.(measure).params.bgFitRange = nb.bgFitRange;
            EEG.ascent.(measure).params.bgCensor   = p.bgCensor;
        end
        EEG.ascent.(measure).params.freqRange       = freqRange;
        EEG.ascent.(measure).params.winSec          = winSec;
        EEG.ascent.(measure).params.overlap         = psdOverlap;
        EEG.ascent.(measure).params.window          = windowType;
        EEG.ascent.(measure).params.aperiodicMode   = aperiodicMode;
        EEG.ascent.(measure).params.fitFreqRange    = fitFreqRange;
        EEG.ascent.(measure).params.maxPeaks        = maxPeaks;
        EEG.ascent.(measure).params.minPeakHeight   = minPeakHeight;
        EEG.ascent.(measure).params.peakThreshold   = peakThreshold;
        EEG.ascent.(measure).params.peakWidthLimits = peakWidthLimits;
        EEG.ascent.(measure).params.timeResolved    = timeResolved;
        if ~isempty(psd_corrected)
            EEG.ascent.(measure).data.psd_corrected = psd_corrected;
        end
        if timeResolved
            EEG.ascent.(measure).data.exp_slid      = exp_slid;
            EEG.ascent.(measure).data.off_slid      = off_slid;
            EEG.ascent.(measure).data.times_slid    = times_slid;
            EEG.ascent.(measure).data.freqs_slid    = freqs_slid;
            EEG.ascent.(measure).data.psd_slid      = psd_slid;
            EEG.ascent.(measure).data.psd_corr_slid = psd_corr_slid;
            EEG.ascent.(measure).data.fiterr_slid = fiterr_slid;
            EEG.ascent.(measure).data.peaks_slid  = peaks_slid;
        end
    otherwise
        EEG.ascent.(measure).data = entropy;
end
EEG.ascent.(measure).domain              = domain;
EEG.ascent.(measure).electrode_labels    = chanLabels;   % IC1..ICn when domain = 'ica'
EEG.ascent.(measure).electrode_locations = chanlocs;     % scalp channels ICs project onto
if isICA
    % Saved so the back-projected figures can be reproduced from the .set alone
    EEG.ascent.(measure).icawinv     = icawinv;
    EEG.ascent.(measure).icachansind = icachansind;
    % ICLabel class and equivalent dipole of each IC, when the dataset has them
    icl = [];
    if isfield(EEG,'etc') && isstruct(EEG.etc) && isfield(EEG.etc,'ic_classification') ...
            && isfield(EEG.etc.ic_classification,'ICLabel')
        icl = EEG.etc.ic_classification.ICLabel;
    end
    dip = [];
    if isfield(EEG,'dipfit') && ~isempty(EEG.dipfit), dip = EEG.dipfit; end
    if ~isempty(icl) || ~isempty(dip)
        EEG.ascent.(measure).ic_info = ascent_ic_info(size(icawinv,2), icl, dip, chanlocs, [], icawinv);
    end
end
if isMultiscale
    EEG.ascent.(measure).scales = scales;
    sc = scales;   % mMSE returns labels; its scale factors are in info.scales
    if iscell(sc) && exist('info','var') && isstruct(info) && isfield(info,'scales'), sc = info.scales; end
    if isnumeric(sc) && ~isempty(sc)
        EEG.ascent.(measure).timescales = double(sc) / fs;   % seconds
    end
end
if ~isempty(p.timebase)
    EEG.ascent.(measure).timebase = struct('rate', p.timebase, 'tau', tau, 'higuchi_k', higK);
end
if ~isempty(covariates)
    EEG.ascent.(measure).covariates = covariates;
end
if exist('info','var')
    EEG.ascent.(measure).info = info;
end

% ----------------------------
% Surrogate test (optional)
% ----------------------------
if p.surrogates > 0 && strcmpi(measure, 'attractor')
    warning(['ascent_compute: the surrogates keep the power spectrum, which fixes the axis ratio: ' ...
        'they differ from the data only by edge effects (about 1e-5 on the sample dataset), so p ' ...
        'says nothing about structure beyond the spectrum. Compare the clouds with their surrogate ' ...
        'in the figure, or use Irreversibility or EnvDFA for a test.']);
end
if p.surrogates > 0
    EEG.ascent.(measure).surrogates = surrogate_test(EEG, p, measure, data, isICA, chanIdx, ...
        EEG.ascent.(measure).data);
end

% ----------------------------
% VISUALIZATIONS | PLOTS
% ----------------------------
if vis
  try   % a plotting error must not lose the results computed above
    if nChan > 1
        % Remove scale 1 for std and var coarse-graining (the SD of one sample
        % is 0). Only when scale 1 is there: most measures start at scale 2.
        if ~isempty(coarsing) && contains(lower(coarsing), {'std' 'sd' 'standard deviation' 'var' 'variance'}) ...
                && isnumeric(scales) && ~isempty(scales) && scales(1) == 1
            entropy(:,1) = [];
            scales(1) = [];
        end

        % Arguments appended to every ascent_plot call: scale frequency
        % labels (multiscale) and the ICA domain
        icaArgs = {};
        if size(entropy,2) > 1 && ~isempty(scaleFreq) && scaleFreq
            infoArg = [];
            if exist('info','var'), infoArg = info; end
            sf = scale_frequencies(measure, scales, fs, coarsing, infoArg);
            if ~isempty(sf.hz), icaArgs = {'scaleFreq', sf}; end
        end
        % Scale axes: the scale factors (mMSE returns labels; its numbers are in
        % info.scales), or in ms when the scales were set in time
        plotScales = scales;
        if iscell(scales) && exist('info','var') && isstruct(info) && isfield(info,'scales')
            plotScales = info.scales;
        end
        if isMultiscale && (~isempty(p.timescales) || ~isempty(p.timebase)) && isnumeric(plotScales)
            plotScales = round(1000 * double(plotScales) / fs, 3, 'significant');
            icaArgs = [icaArgs, {'scaleUnit', 'ms'}];
        end
        if isICA && ~any(strcmpi(measure, {'mvFuzzEn','RCmvMFE'}))   % one value for all ICs: no map
            icaArgs = [icaArgs, {'ICA', true, 'icawinv', icawinv}];
            if isfield(EEG,'dipfit') && ~isempty(EEG.dipfit)
                icaArgs = [icaArgs, {'dipfit', EEG.dipfit}];
            end
            if ~isempty(icl), icaArgs = [icaArgs, {'iclabel', icl}]; end
        end

        switch lower(measure)
            case 'exsent'
                ascent_plot(HD,  chanlocs, 'SampEn of durations',                    [], icaArgs{:});
                ascent_plot(HA,  chanlocs, 'SampEn of amplitudes',                   [], icaArgs{:});
                ascent_plot(HDA, chanlocs, 'Joint SampEn of durations & amplitudes', [], icaArgs{:});

            case 'envdfa'
                for b = find(any(isfinite(dfaExp), 1))
                    ascent_plot(dfaExp(:,b), chanlocs, sprintf('Envelope DFA, %g-%g Hz', info.bands(b,:)), [], icaArgs{:}, 'valueLabel', 'DFA exponent');
                end
                plot_EnvDFA(info, dfaExp);

            case 'irreversibility'
                for k = 1:size(irrOrd, 2)
                    ascent_plot(irrOrd(:,k), chanlocs, sprintf('Irreversibility, lag %.3g ms', info.lags_ms(k)), [], icaArgs{:}, 'valueLabel', 'Forward-backward distance');
                end

            case 'attractor'
                for k = 1:size(attRatio, 2)
                    ascent_plot(attRatio(:,k), chanlocs, sprintf('Attractor, delay %.3g ms', info.delays_ms(k)), [], icaArgs{:}, 'valueLabel', 'Axis ratio (shortest / longest)');
                end
                plot_attractor_examples(data, fs, attRatio, chanLabels, p.attractorDelays, breaks);

            case 'aperiodic'
                ascent_plot(exponent, chanlocs, 'Aperiodic', [], offset, freqs, psd, psd_corrected, ...
                    icaArgs{:}, 'alphaPower', struct('raw',alpha_raw,'osc',alpha_osc,'band',alphaBand));
                if timeResolved
                    ascent_plot(exp_slid, chanlocs, 'Aperiodic', [], off_slid, ...
                        freqs_slid, psd_slid, psd_corr_slid, times_slid, icaArgs{:});
                end

            case 'mmse'
                hasTime = exist('info','var') && isstruct(info) && isfield(info,'mse_time') ...
                          && ~isempty(info.mse_time);
                if hasTime
                    plot_mMSE_timecourse(info.mse_time, info.time_sec, scales);
                end
                if ~info.TimeOnly && ~all(isnan(entropy(:)))
                    ascent_plot(entropy, chanlocs, measure, plotScales, icaArgs{:});
                end
            otherwise
                ascent_plot(entropy, chanlocs, measure, plotScales, icaArgs{:});
        end
    elseif strcmpi(measure, 'envdfa')
        plot_EnvDFA(info, dfaExp);   % fluctuation curves; no map for one signal
    elseif strcmpi(measure, 'attractor')
        plot_attractor_examples(data, fs, attRatio, chanLabels, p.attractorDelays, breaks);
    else
        disp("Ascent's visualizations require more than 1 signal.");
    end
  catch ME
    warning('ascent_compute: plotting failed (%s); the results are kept.', ME.message);
  end
end


% ----------------------------
% Command history (eegh): every setting that was used, so that replaying it
% reproduces the result
% ----------------------------
try
    com = history_command(p, {EEG.chanlocs.labels});
catch ME
    warning('ascent_compute: no history command (%s).', ME.message);
    com = '';
end

% Save dataset with new outputs
% ⚠ GUARD (2026-10-04): this save once OVERWROTE sourced data files. Batch
% scripts that compute on a sliced copy of a dataset (e.g. tmp = EEG;
% tmp.data = EEG.data(:, s1:s2)) inherit EEG.filename/filepath, so the save
% silently replaced the ORIGINAL .set on disk with the one-block copy.
% Behaviour now:
%   'save', 'auto' (default): save ONLY when the data in memory are identical
%       to the data in the file, i.e. when saving is actually safe; otherwise
%       SKIP with a notice (outputs are in EEG.ascent in memory either way -
%       callers who need them on disk should save under their own filename).
%   'save', 'never': never touch disk.
%   'save', 'always': old behaviour (explicitly requested overwrite).
if isfield(p, 'save') && ~isempty(p.save)
    saveOpt = lower(char(p.save));
else
    saveOpt = 'auto';
end
doSave = false;
switch saveOpt
    case 'never'
        doSave = false;
    case 'always'
        doSave = true;
    case 'auto'
        % Save ONLY when the in-memory dataset still matches the file it
        % claims to come from: channel count, sample count, event count,
        % then the data themselves (filtering, re-referencing, IC removal
        % and interpolation leave the three counts unchanged). A plain GUI
        % flow (load -> compute -> save, no processing in between) still
        % saves exactly as before. Anything that cannot be verified is not
        % saved.
        try
            assert(~isempty(EEG.filename) && ~isempty(EEG.filepath));
            % never the sample dataset shipped with the plugin
            assert(~(strcmpi(EEG.filename, 'ascent_sample_data.set') && ...
                     exist(fullfile(EEG.filepath, 'eegplugin_ascent.m'), 'file') == 2));
            fpath = fullfile(EEG.filepath, EEG.filename);
            assert(exist(fpath, 'file') == 2);
            % '-mat': a .set file is read as ASCII otherwise, which errored and
            % made this check refuse every save since 2026-10-04
            if ismember('EEG', who('-file', fpath))          % older .set: one EEG variable
                S0 = load('-mat', fpath, 'EEG');  S0 = S0.EEG;
            else
                S0 = load('-mat', fpath, 'nbchan', 'pnts', 'event');
            end
            sigNow  = sprintf('%d:%d:%d', EEG.nbchan, EEG.pnts, numel(EEG.event));
            sigFile = sprintf('%d:%d:%d', S0.nbchan, S0.pnts, numel(S0.event));
            doSave = strcmp(sigNow, sigFile);
            if doSave
                S1 = pop_loadset('filename', EEG.filename, 'filepath', EEG.filepath, ...
                    'verbose', 'off', 'check', 'off');
                if ischar(S1.data), S1 = eeg_checkset(S1, 'loaddata'); end
                doSave = isequaln(single(EEG.data(:)), single(S1.data(:)));
                if ~doSave
                    disp('The data differ from the file on disk: not overwriting it.');
                end
            end
        catch
            doSave = false;   % cannot verify -> do not risk overwriting
        end
    otherwise
        warning('ascent_compute: unknown ''save'' option ''%s''; not saving.', saveOpt);
        doSave = false;
end
if doSave
    disp("Saving the ASCENT outputs in the .set file (the data are unchanged; the file is rewritten from the current EEG structure).")
    try
        EEG = pop_saveset(EEG, 'filename', EEG.filename, 'filepath', EEG.filepath);
    catch ME
        warning('ascent_compute: could not save the dataset (%s); the outputs are in EEG.ascent.', ME.message);
    end
else
    disp("ASCENT outputs kept in EEG.ascent (in memory only; dataset on disk NOT overwritten).")
end

disp('Done!');
fprintf('Time to compute: %.2f minutes.\n', toc(tstart)/60);
disp('All outputs are stored in EEG.ascent.');


%% Command history
function want = clean_labels(chanlist)   % no closing END, as below
% Labels as a cell column, without blanks; labels may contain spaces
want = strtrim(cellstr(string(chanlist(:))));
want(cellfun(@isempty, want)) = [];


function s = literal(v)
% MATLAB expression for a setting value, exact when replayed
if ischar(v) || isstring(v)
    s = sprintf('''%s''', strrep(char(v), '''', ''''''));
else
    s = mat2str(v);
    if ~isequal(str2num(s), v), s = mat2str(v, 17); end %#ok<ST2NM>
end


function s = time_to_scales(t, fs, strict)
% Whole-sample scale factors for time scales t (seconds) at fs Hz. Scales
% shorter than one sample are an error when given ('timescales'), and are
% dropped with a warning when derived from 'timebase'.
f = t(:)' * fs;
s = round(f);
if any(s < 1)
    if strict
        error('ascent_compute: time scale(s) %s s shorter than one sample at %g Hz.', mat2str(t(s < 1), 4), fs);
    end
    warning('ascent_compute: time scale(s) %s s are shorter than one sample at %g Hz and are left out.', ...
        mat2str(t(s < 1), 4), fs);
    f = f(s >= 1); s = s(s >= 1);
    if isempty(s), error('ascent_compute: no time scale of at least one sample at %g Hz.', fs); end
end
moved = abs(s - f) ./ f > .05;
if any(moved)
    warning('ascent_compute: at %g Hz, the time scale(s) %s s become %s s (whole samples).', ...
        fs, mat2str(f(moved) / fs, 4), mat2str(s(moved) / fs, 4));
end
su = unique(s);
if numel(su) < numel(s)
    dup = su(histcounts(s, [su - .5, su(end) + .5]) > 1);
    warning(['ascent_compute: at %g Hz, time scales %s s fall on the same number of samples (%s) and ' ...
        'are computed once. Use .timescales to align datasets.'], fs, ...
        mat2str(f(ismember(s, dup)) / fs, 4), mat2str(dup));
end
s = su;


function keys = setting_keys()
% p field and the name ascent_get_params reads it under, for every setting
keys = { ...
    'domain','domain'; 'tau','tau'; 'm','m'; 'r','r'; 'vis','vis'; 'parallel','parallel'; ...
    'progress','progress'; 'coarsing','coarsing'; 'num_scales','num_scales'; ...
    'timescales','timescales'; 'kmax','kmax'; 'timebase','timebase'; ...
    'dfaBands','dfabands'; 'dfaFitRange','dfafitrange'; 'irrevLags','irrevlags'; 'attractorDelays','attractordelays'; ...
    'IncludeScale1','includescale1'; 'zNorm','znorm'; 'filter_mode','filter_mode'; ...
    'FilterType','filtertype'; 'StartPoints','startpoints'; 'scaleFreq','scalefreq'; ...
    'TimeWin','timewin'; 'TimeStep','timestep'; 'TimeOnly','timeonly'; 'n','n'; ...
    'kernel_meth','kernel'; 'blocksize','blocksize'; 'fuzzy_mode','fuzzy_mode'; ...
    'freqRange','freqrange'; 'winSec','winsec'; 'psdOverlap','overlap'; 'windowType','window'; ...
    'aperiodicMode','aperiodicmode'; 'fitFreqRange','fitfreqrange'; 'maxPeaks','maxpeaks'; ...
    'minPeakHeight','minpeakheight'; 'peakThreshold','peakthreshold'; ...
    'peakWidthLimits','peakwidthlimits'; 'correctAperiodic','correctaperiodic'; ...
    'alphaBand','alphaband'; 'apBackground','apbackground'; 'bgFitRange','bgfitrange'; ...
    'bgCensor','bgcensor'; 'timeResolved','timeresolved'; 'slidWinSec','slidwinsec'; ...
    'slidOverlap','slidoverlap'; 'slidNAvg','slidnavg'; ...
    'slidPeakWidthLimits','slidpeakwidthlimits'; 'spectralCovariates','spectralcovariates'; ...
    'surrogates','surrogates'; 'surrogateMethod','surrogatemethod'; 'surrogateSeed','surrogateseed'; ...
    'surrogateMatchEnds','surrogatematchends'; ...
    'save','save'};


function com = history_command(p, allLabels)
% One name-value pair per setting that was used, as ascent_get_params reads them
keys = setting_keys();
want = clean_labels(p.chanlist);
if isempty(want) || isequal(want(:), allLabels(:))
    chans = '''all''';
else
    chans = ['{' strjoin(cellfun(@literal, want, 'UniformOutput', false), ',') '}'];
end
com = sprintf('EEG = ascent_compute(EEG, ''measure'', ''%s'', ''chanlist'', %s', p.measure, chans);
for k = 1:size(keys,1)
    v = p.(keys{k,1});
    if isempty(v), continue, end
    com = sprintf('%s, ''%s'', %s', com, keys{k,2}, literal(v));
end
com = [com ');'];


%% Surrogate test: the same measure, with the same settings, on surrogates
function st = surrogate_test(EEG, p, measure, data, isICA, chanIdx, orig)
n    = p.surrogates;
rs   = RandStream('mt19937ar', 'Seed', p.surrogateSeed);   % one reproducible sequence
args = {'measure', p.measure, 'chanlist', p.chanlist};
keys = setting_keys();
for k = 1:size(keys,1)
    v = p.(keys{k,1});
    if ~isempty(v), args = [args, keys(k,2), {v}]; end %#ok<AGROW>
end
args = [args, {'vis', false, 'save', 'never', 'spectralcovariates', false, 'surrogates', 0, 'progress', false}];
fprintf('Surrogate test: %s on %d %s surrogates (seed %g)...\n', measure, n, p.surrogateMethod, p.surrogateSeed);
if ~isempty(segment_starts(EEG))
    warning('ascent:surrogateJoined', ['ascent_compute: the surrogates are made from the ' ...
        'joined epochs or segments, so they also carry the jumps between them, which the ' ...
        'measure on the original never crosses. Read this test with caution.']);
end
ws = warning('off', 'all');   % the same warnings as for the original, n times
restoreWarnings = onCleanup(@() warning(ws));
% The segment whose ends match; the measure is recomputed on it, so that the
% original and the surrogates have the same samples
idx = 1:size(data,2);
if p.surrogateMatchEnds, idx = surrogate_segment(data); end
trimmed = numel(idx) < size(data,2);
if trimmed
    EEG  = segment_dataset(EEG, idx);
    data = data(:, idx);
end
gauss = strcmp(p.surrogateMethod, 'gaussphase');
if gauss
    [~, sinfo] = compute_surrogates(data, 'Method', 'gaussphase', 'N', 1, 'Seed', 0);
    data = sinfo.tested;          % the rank-Gaussianized signals
    EEG  = with_signals(EEG, isICA, chanIdx, data);
end
if trimmed || gauss               % the original is the measure of the signal tested
    evalc('E = ascent_compute(EEG, args{:});');
    orig = E.ascent.(measure).data;
end
isStruct = isstruct(orig);
if isStruct, fn = fieldnames(orig)'; else, fn = {'data'}; end
vals  = cell(1, numel(fn));
iters = nan(1, n);
for k = 1:n
    % data are already transformed for 'gaussphase': phase-randomize them
    m = p.surrogateMethod; if strcmp(m, 'gaussphase'), m = 'phase'; end
    [Sk, sinfo] = compute_surrogates(data, 'Method', m, 'Stream', rs);
    iters(k) = sinfo.iterations;
    E = with_signals(EEG, isICA, chanIdx, Sk);
    evalc('E = ascent_compute(E, args{:});');
    out = E.ascent.(measure).data;
    for f = 1:numel(fn)
        if isStruct, v = out.(fn{f}); else, v = out; end
        vals{f} = cat(3, vals{f}, v);
    end
    if p.progress, fprintf('  surrogate %d/%d done\n', k, n); end
end
clear restoreWarnings
st = struct('method', p.surrogateMethod, 'n', n, 'seed', p.surrogateSeed, 'iterations', iters, ...
    'samples', idx([1 end]), 'n_samples', numel(idx), ...
    'note', ['diff = original - surrogate mean on the segment tested; z = diff/(sd*sqrt(1+1/n)), ' ...
             'about t with n-1 df under the null; p = two-sided rank p of |value - mean of all n+1|, ' ...
             'exact under the null, at least 1/(n+1)']);
for f = 1:numel(fn)
    if isStruct, o = orig.(fn{f}); else, o = orig; end
    V  = vals{f};
    mu = mean(V, 3, 'omitnan');
    sd = std(V, 0, 3, 'omitnan');
    % Under the null the original and the n surrogates are exchangeable, so the
    % rank test centres on the mean of all n+1 values (centring on the
    % surrogates alone pulls the centre toward each surrogate: 6.2% of p <= .05)
    ma = mean(cat(3, V, o), 3, 'omitnan');
    r  = struct('original', o, 'mean', mu, 'sd', sd, 'diff', o - mu, ...
        'z', (o - mu) ./ (sd * sqrt(1 + 1/n)), ...
        'p', (1 + sum(abs(V - ma) >= abs(o - ma), 3)) ./ (n + 1), 'values', V);
    r.p(isnan(o) | any(isnan(V), 3)) = NaN;   % no value, no test (a comparison with NaN counts as 0)
    if isStruct, st.(fn{f}) = r;
    else, for g = fieldnames(r)', st.(g{1}) = r.(g{1}); end
    end
end


function E = with_signals(EEG, isICA, chanIdx, X)
% The dataset with the analysed signals replaced by X
E = EEG; E.filename = ''; E.filepath = '';
if isICA
    E.icaact = reshape(cast(X, 'like', EEG.icaact), size(EEG.icaact));
else
    E.data(chanIdx,:) = cast(X, 'like', EEG.data);
end


function E = segment_dataset(EEG, idx)
% The dataset restricted to samples idx of its (flattened) time axis
E = EEG; E.filename = ''; E.filepath = '';
brk = segment_starts(EEG) - idx(1) + 1;   % kept for the measures that do not cross them
brk = brk(brk >= 2 & brk <= numel(idx));
E.data = reshape(EEG.data, size(EEG.data,1), []);
E.data = E.data(:, idx);
if ~isempty(EEG.icaact)
    A = reshape(EEG.icaact, size(EEG.icaact,1), []);
    E.icaact = A(:, idx);
end
E.pnts = numel(idx); E.trials = 1; E.xmin = 0; E.xmax = (E.pnts-1) / E.srate;
E.times = (0:E.pnts-1) / E.srate * 1000;
E.event = []; E.epoch = []; E.urevent = [];
if ~isempty(brk)
    E.event = struct('type', 'boundary', 'latency', num2cell(brk - .5));
end


function plot_attractor_examples(data, fs, ratio, labels, delays, breaks)
% Clouds of the signals with the lowest, median and highest ratio at the first delay
ok = find(isfinite(ratio(:,1)));
if isempty(ok), return, end
[~, o] = sort(ratio(ok,1));
pick = unique(ok(o(unique(round([1 (numel(o)+1)/2 numel(o)])))), 'stable');
lab = labels(pick);
if numel(ok) > 3
    tag = {'lowest ratio', 'median ratio', 'highest ratio'};
    lab = strcat(lab, {' ('}, tag(1:numel(pick)), {')'});
end
plot_Attractor(double(data(pick,:)), fs, 'Delays', delays, 'Labels', lab, 'Breaks', breaks);


function tf = is_boundary(ev)
% Boundary events: type 'boundary', or -99 with EEGLAB's numeric event types
tf = cellfun(@(t) ((ischar(t) || isstring(t)) && strcmp(t,'boundary')) || ...
    (isnumeric(t) && isscalar(t) && t == -99), {ev.type});


function b = segment_starts(EEG)
% First sample of each continuous segment after the first one, on the flattened
% time axis: epochs, or boundary events (latencies between two samples: x.5)
b = [];
if EEG.trials > 1
    b = EEG.pnts * (1:EEG.trials-1) + 1;
elseif isfield(EEG,'event') && ~isempty(EEG.event) && isfield(EEG.event,'type') && isfield(EEG.event,'latency')
    isBnd = is_boundary(EEG.event);
    b = unique(ceil([EEG.event(isBnd).latency]));
    b = b(b >= 2 & b <= EEG.pnts);
end


%% Spectral covariates: aperiodic fit, alpha and band power of the analysed signals
function cv = spectral_covariates(data, fs, p, breaks)   % no closing END, as below
% A signal with no usable data has no spectrum: NaN, not a perfect flat fit
dead = any(~isfinite(data), 2) | ~(std(double(data), 0, 2) > 0);
data(dead,:) = 0;
[psd, freqs] = compute_psd(data, fs, 'Breaks', breaks, 'freqRange', psd_range(p, fs), 'winSec', p.winSec, ...
    'overlap', p.psdOverlap, 'window', p.windowType, 'detrend', true, ...
    'Parallel', p.parallel, 'Progress', false);
wfreqs = freqs; wpsd = psd;                    % wider for a censored background fit
inRange = freqs >= p.freqRange(1) & freqs <= p.freqRange(2);
freqs = freqs(inRange); psd = psd(:, inRange);
nBins = nnz(freqs >= p.fitFreqRange(1) & freqs <= p.fitFreqRange(2));
if nBins < 20
    warning(['ascent_compute: only %d frequency bins in the aperiodic fit range at %g Hz: the ' ...
        'covariates are unreliable (set ''freqrange'' and ''fitfreqrange'').'], nBins, fs);
end
[cv.exponent, cv.offset, fi] = compute_AperiodicFit(freqs, psd, ...
    'FreqRange', p.fitFreqRange, 'AperiodicMode', p.aperiodicMode, 'MaxPeaks', p.maxPeaks, ...
    'MinPeakHeight', p.minPeakHeight, 'PeakThreshold', p.peakThreshold, ...
    'PeakWidthLimits', p.peakWidthLimits, 'Parallel', p.parallel, 'Progress', false);
knee = [];
if strcmpi(p.aperiodicMode, 'knee'), knee = cellfun(@(k) k(2), fi.knee); end
nb = alpha_rules(freqs, psd, wfreqs, wpsd, p, cv.exponent, cv.offset, knee);
cv.alpha_raw = nb.raw; cv.alpha_osc = nb.osc; cv.alpha_div = nb.div;
% Largest fitted peak inside the alpha band ([CF power BW] per peak)
cv.alpha_peak_freq = nan(size(cv.exponent));
for k = 1:numel(fi.peak_params)
    pk = fi.peak_params{k};
    if isempty(pk), continue, end
    in = pk(:,1) >= p.alphaBand(1) & pk(:,1) <= p.alphaBand(2);
    if any(in)
        pk = pk(in,:); [~, j] = max(pk(:,2));
        cv.alpha_peak_freq(k) = pk(j,1);
    end
end
cv.r2            = fi.r_squared;
% Fitted background in the alpha band (mean of the aperiodic model there). With
% alpha_raw it gives the oscillatory part under any rule: alpha_osc = raw - bg
% (subtraction) or log10(raw ./ bg) (division). The two rules can give effects of
% opposite sign; log10 of raw and bg as covariates together make a control that
% does not depend on the rule.
cv.alpha_bg      = cv.alpha_raw - cv.alpha_osc;
% Log power in five bands of the same spectrum: alpha and the aperiodic fit alone
% leave much of the spectral share of an entropy effect (theta and beta changes).
fmax = freqs(end);
cv.bands = [max(1, freqs(1)) 4; 4 p.alphaBand(1); p.alphaBand; p.alphaBand(2) 30; 30 max(30, fmax)];   % actual edges
cv.bandNames = {'delta','theta','alpha','beta','gamma'};
inBand = {freqs >= 1 & freqs < 4, freqs >= 4 & freqs < p.alphaBand(1), ...
    freqs >= p.alphaBand(1) & freqs <= p.alphaBand(2), ...   % as alpha_raw
    freqs > p.alphaBand(2) & freqs < 30, freqs >= 30 & freqs <= fmax & fmax > 30};
cv.bandpower_log = nan(size(psd,1), 5);
for j = 1:5
    if any(inBand{j}), cv.bandpower_log(:,j) = log10(mean(psd(:,inBand{j}), 2)); end
end
for f = {'exponent','offset','alpha_raw','alpha_osc','alpha_bg','alpha_div','alpha_peak_freq','r2'}
    cv.(f{1})(dead) = NaN;
end
cv.bandpower_log(dead,:) = NaN;
cv.alphaBand     = p.alphaBand;
cv.freqRange     = p.fitFreqRange;
cv.aperiodicMode = p.aperiodicMode;
cv.alpha_osc_rule = 'alpha_raw minus the fitted aperiodic power (subtraction, lambda = 0)';
cv.alpha_div_rule = 'alpha_osc divided by the fitted aperiodic power (division, lambda = 1)';
cv.apBackground  = p.apBackground;
if strcmpi(p.apBackground, 'censored'), cv.bgFitRange = nb.bgFitRange; cv.bgCensor = p.bgCensor; end


%% Alpha power under both background rules
function nb = alpha_rules(freqs, psd, wfreqs, wpsd, p, exponent, offset, knee)
% Background b in p.alphaBand: the specparam model (exponent, offset, knee) or,
% with 'apbackground' 'censored', a power law fitted to the wider spectrum wpsd
% (frequencies wfreqs) over p.bgFitRange with p.bgCensor left out. raw is the
% total band power T, osc = T - b (lambda = 0), div = osc ./ b (lambda = 1) and
% model the background at freqs (the corrected PSD is psd ./ model).
% compute_AperiodicBandPower evaluates the model in every case.
if strcmpi(p.apBackground, 'censored')
    [nb.bg_exponent, nb.bg_offset, fi] = compute_CensoredFit(wfreqs, wpsd, ...
        'FitRange', p.bgFitRange, 'Censor', p.bgCensor);
    nb.bgFitRange = fi.fitRange;
    [nb.raw, nb.osc, nb.model] = compute_AperiodicBandPower(freqs, psd, nb.bg_exponent, ...
        nb.bg_offset, p.alphaBand);
    nb.label = 'censored power-law';
elseif isempty(knee)
    [nb.raw, nb.osc, nb.model] = compute_AperiodicBandPower(freqs, psd, exponent, offset, p.alphaBand);
    nb.label = 'specparam';
else
    [nb.raw, nb.osc, nb.model] = compute_AperiodicBandPower(freqs, psd, exponent, offset, ...
        p.alphaBand, knee);
    nb.label = 'specparam (knee)';
end
nb.div = nb.osc ./ (nb.raw - nb.osc);


function r = psd_range(p, fs)
% PSD range: 'freqrange', widened to the censored background's fit range
r = p.freqRange;
if strcmpi(p.apBackground, 'censored')
    r = [min(r(1), p.bgFitRange(1)), max(r(2), min(p.bgFitRange(2), fs/2))];
end


%% Frequency kept at each scale, for the plot labels
function sf = scale_frequencies(measure, scales, fs, coarsing, info)
% sf.hz: [nScales x 1] upper frequency (Hz) or [nScales x 2] band; empty when
% the scales have no frequency mapping. sf.approx: true for coarse-graining.
sf = struct('hz', [], 'approx', false);
nyq = fs/2;
isSDvar = ~isempty(coarsing) && contains(lower(coarsing), {'std','sd','standard deviation','var'});
if strcmpi(measure, 'mmse') && isstruct(info) && isfield(info, 'filter_mode') ...
        && ~strcmpi(info.filter_mode, 'none')
    if strcmpi(info.filter_mode, 'lowpass'), sf.hz = info.bands(:,2);
    else,                                    sf.hz = info.bands;
    end
    return
end
if isSDvar
    warning(['ascent_compute: no frequency labels for SD or variance coarse-graining: the SD ' ...
        'of each window is not a filter, so a scale has no frequency range.']);
    return
end
if ~iscell(scales),                                  sc = double(scales(:));
elseif isstruct(info) && isfield(info, 'scales'),    sc = double(info.scales(:));
else,                                                sc = 2:numel(scales)+1;
end
sf.hz     = nyq ./ sc(:);
sf.approx = true;
warning(['ascent_compute: scale frequencies are approximate. Averaging s samples is a weak ' ...
    'low-pass filter (gain -3.9 dB at Nyquist/s, side lobes about -13 dB), so activity above ' ...
    'Nyquist/s leaks into scale s and aliases. Each label is the upper limit Nyquist/s; the ' ...
    'entropy at a scale still depends on all the power below it (Kosciessa et al. 2020).']);


%% Dataset checks (before computing)
function hasLocs = check_dataset(EEG)   % no closing END: the main function has none
if isempty(EEG) || ~isfield(EEG,'data') || isempty(EEG.data), error('Empty dataset.'); end
if isempty(EEG.chanlocs) || isempty(EEG.chanlocs(1).labels), error('No channel labels.'); end
% Locations are needed for the scalp maps only: for signals such as source
% time series or ECG, the figures show bar charts by label instead
hasLocs = isfield(EEG.chanlocs,'X') && any(arrayfun(@(c) ~isempty(c.X), EEG.chanlocs));
if ~hasLocs
    warning(['ascent_compute: no electrode locations, so bar charts by label replace the scalp ' ...
        'maps. For scalp maps, import coordinates in Edit > Channel locations.']);
end
if isempty(EEG.ref)
    warning('EEG data not referenced. Referencing is strongly recommended (e.g., average-reference).');
end


%% Sampling rate and length (before computing)
function check_rate_and_length(measure, fs, nPts, inTime, isMultiscale, scaleList, defScales, m, timeOnly)
% Warnings on the sampling rate and the data length, from the 2026 simulation
% and test-retest study (assess_rate_and_length.m). Identifiers
% 'ascent:samplingRate' and 'ascent:shortData' turn them off.
persistent warnedRates

% Rate: once per MATLAB session and rate (not for the measures set in Hz, s or ms)
ws = warning('query', 'ascent:samplingRate');
if ~any(strcmpi(measure, {'aperiodic','envdfa','irreversibility','attractor'})) && abs(fs - 256) > 1e-9 && ~inTime && ~any(warnedRates == fs) && strcmp(ws.state, 'on')
    warnedRates(end+1) = fs;   % only when shown: a silenced call does not use it up
    warning('ascent:samplingRate', ['ascent_compute: data at %g Hz. Entropy and fractal values ' ...
        'depend on the sampling rate (on simulated EEG, the same settings at 512-1024 Hz moved ' ...
        'them by a median 1-5 between-subject SDs from their value at 256 Hz). Compare data recorded ' ...
        'at one rate only. To pool rates, low-pass every dataset below the lowest rate''s ' ...
        'anti-alias corner and resample all of them to one rate (pop_resample), which was ' ...
        'exact on band-limited data. ''timebase'' and ''timescales'' come close only at 2 or 4 ' ...
        'times the reference rate for MFE, CMFE, RCMFE with mean coarse-graining, RCmvMFE, ' ...
        'mvFuzzEn and HigFracDim, and at 2 times for mMSE. This ' ...
        'warning is shown once per rate and session.'], fs);
end

% Length
if timeOnly, return; end
dur = nPts / fs;
if strcmpi(measure, 'envdfa')
    if dur < 120
        warning('ascent:shortData', ['ascent_compute: %.3g s of data. The exponent needs at least ' ...
            '2 min (Diachenko et al. 2024), better 5 min or more: windows go up to 10%% of the ' ...
            'data, and bands left with fewer than 4 window lengths give NaN.'], dur);
    end
    return
elseif strcmpi(measure, 'attractor')
    return
elseif strcmpi(measure, 'irreversibility')
    if dur < 60
        warning('ascent:shortData', ['ascent_compute: %.3g s of data. The index has a floor above ' ...
            '0 that rises as data get shorter: compare equal lengths only, and against surrogates.'], dur);
    end
    return
end
if dur < 20 && ~strcmpi(measure, 'fracdim')
    warning('ascent:shortData', ['ascent_compute: %.3g s of data. On 40 eyes-closed recordings, ' ...
        'the lower bound of split-half reliability (ICC) reached .75 at 20 s for SampEn, FuzzEn, ' ...
        'HigFracDim, mvFuzzEn, the aperiodic fit and scale 2 of the multiscale measures, and ' ...
        'coarse scales need more (ExSEnt stayed below .7 at every length). Use at least 20 s, ' ...
        'and the same length in every condition.'], dur);
end
if isMultiscale && any(strcmpi(measure, {'mse', 'mmse'}))
    if strcmpi(measure, 'mse'), mname = 'MSE'; else, mname = 'mMSE'; end
    if isempty(scaleList), sc = defScales; else, sc = scaleList(:)'; end
    need = 30^m;   % samples per coarse-grained series (900 for m = 2, as Grandy et al. 2016 advise)
    short = sc(nPts ./ sc < need);
    if ~isempty(short)
        warning('ascent:shortData', ['ascent_compute: from scale %d, %s has fewer than %d samples per ' ...
            'coarse-grained series (30^m for m = %d; %d samples at %g Hz). Sample entropy is ' ...
            'biased and noisy there: on simulated EEG it needed about 900-1500 samples per series ' ...
            '(%.3g s at scale %d). Read these scales with care or use more data.'], ...
            short(1), mname, need, m, nPts, fs, need * max(sc) / fs, max(sc));
    elseif strcmpi(measure, 'mse') && dur < 30 && any(sc >= 5) && dur >= 20
        warning('ascent:shortData', ['ascent_compute: %.3g s of data. On 40 eyes-closed ' ...
            'recordings, MSE needed 30 s for a split-half reliability (ICC) lower bound of .75 ' ...
            'from scale 5.'], dur);
    end
end
