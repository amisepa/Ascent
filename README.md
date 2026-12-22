
<p align="center" width="100%">
  <img width="30%" alt="ASCENT logo" src="img/ascent_logo.png">
</p>

# ASCENT

**Aperiodic Signal Complexity Estimation for Neurophysiological Time series**

ASCENT is an EEGLAB plugin to compute entropy, fractal, and aperiodic (1/f) measures on M/EEG data, either on the scalp channels or on the independent components (ICs). It can also be used on any other multichannel signal that EEGLAB can import (e.g., iEEG, ECoG, local field potentials). All measures can be computed from a graphical interface or from the command line, with the same parameters.

## Measures supported

Uniscale measures:
- Sample entropy (SampEn; Richman & Moorman, 2000)
- Fuzzy entropy (FuzzEn; Chen et al., 2009)
- Extrema-segmented entropy (ExSEnt; Kamali et al., 2026), on the durations and amplitudes of the signal's extrema segments
- Fractal dimension, box-counting (FracDim; Esteller et al., 2001)
- Higuchi fractal dimension (HigFracDim; Higuchi, 1988)
- Detrended fluctuation analysis of band-limited amplitude envelopes (EnvDFA; Linkenkaer-Hansen et al., 2001; Hardstone et al., 2012), with the coefficient of variation of the envelope
- Time irreversibility (Irreversibility; ordinal patterns, Zanin et al., 2020, and skewness of the increments)
- Attractor plots: delay-embedding clouds of each signal beside a surrogate (Attractor; after Eagleman et al., 2018, 2019), with the axis ratio of their covariance ellipsoid
- Aperiodic exponent and offset of the power spectrum (specparam algorithm; Donoghue et al., 2020), static or time-resolved (SPRiNT; Wilson et al., 2022), and alpha power with the aperiodic background subtracted or divided out, with a test of whether a group effect depends on that choice

Multiscale measures:
- Multiscale entropy (MSE; Costa et al., 2002), with mean, median, standard deviation, or variance coarse-graining (Costa & Goldberger, 2015; Azami & Escudero, 2018)
- Modified multiscale entropy (mMSE; Kosciessa et al., 2020; Kloosterman et al., 2020)
- Multiscale fuzzy entropy (MFE), composite MFE (CMFE; Wu et al., 2013), and refined composite multiscale fuzzy entropy (RCMFE; Azami et al., 2017)

Multivariate measures:
- Multivariate fuzzy entropy (mvFuzzEn; Ahmed & Mandic, 2011; Azami et al., 2016)
- Refined composite multivariate multiscale fuzzy entropy (RCmvMFE; Azami & Escudero, 2017)

All algorithms were modified to significantly increase computation speed while preserving the integrity of the estimates, using vectorization, matrix operations, parallel computing, and blockwise distance calculations that avoid allocating the full pairwise matrix when memory is limited. Some functions used for validation are included from EntropyHub (Flood & Grimm, 2021) and from the original authors of the methods, with their notices.

## Installation

Requires MATLAB with the Signal Processing and the Statistics and Machine Learning toolboxes, and EEGLAB. The Parallel Computing Toolbox is optional. Download or clone this repository into the `plugins` folder of EEGLAB and restart EEGLAB. An **ASCENT** menu then appears in the EEGLAB menu bar.

## Getting started

### Graphical interface

1. Start EEGLAB and click **ASCENT** in the menu bar.

<img alt="ASCENT in the EEGLAB menu bar" src="img/gui_tab.png" width="380" />

2. If no dataset is loaded in EEGLAB, load one from the ASCENT window (*Load dataset...*), or click *Sample dataset* to load the 64-channel BioSemi recording provided with the plugin (resting state with eyes closed, with an ICA decomposition and dipole fits).

<img alt="ASCENT main window" src="img/gui_main.png" width="520" />

3. Select the measure, the data to use (scalp channels or ICs), the channels (all by default), and whether to plot the outputs, track progress in the command window, and use parallel computing. Then click *Ok*.

4. A second window sets the parameters of the selected measure. Default values follow published guidelines (e.g., m = 2, r = 0.15). For the multiscale measures, users can also choose the coarse-graining method and the number of scale factors.

<img alt="Multiscale parameters" src="img/gui_multiscale.png" width="380" />

For the aperiodic measure, this window sets the power spectrum estimation and the spectral parameterization (fixed or knee mode, number and width of the peaks), whether to divide the spectrum by the aperiodic background, whether to also estimate it over time, and which background to use under the alpha power (the specparam model or a censored power law).

<img alt="Aperiodic parameters" src="img/gui_aperiodic.png" width="290" />

5. The outputs are plotted and stored in `EEG.ascent.<measure>` (e.g., `EEG.ascent.RCMFE.data`, channels x scales). The dataset with its outputs is added to EEGLAB, and the command is saved in the EEGLAB history (type `eegh`), so that the same analysis can be run from a script. If the data are identical to those in the dataset's .set file, the outputs are also saved in that file (except for the sample dataset, which stays as shipped).

For the multiscale measures, the figure shows the entropy of each channel at each scale with the high-entropy cluster marked in the margins, the scalp topography of this cluster, and its mean entropy across scales. Below, RCMFE computed on the sample dataset:

<img alt="RCMFE on the sample dataset" src="img/example_rcmfe.png" width="70%" />

## Tutorial: each measure on the sample dataset

The commands below compute each measure on the sample dataset provided with the plugin (64-channel BioSemi, 75 s of resting state with eyes closed, with an ICA decomposition and dipole fits); the settings of the group analysis in the paper are in `ascent_group_analysis.m`. Each call plots its outputs (`'vis', false` to turn this off) and stores them in `EEG.ascent.<measure>`. See `help ascent_compute` for all parameters and `ascent_tutorial.m` for more options.

```matlab
eeglab nogui
pluginPath = fileparts(which('eegplugin_ascent.m'));
EEG = pop_loadset('filename', 'ascent_sample_data.set', 'filepath', pluginPath);
```

### Single-scale measures

```matlab
EEG = ascent_compute(EEG, 'measure', 'SampEn');      % sample entropy
EEG = ascent_compute(EEG, 'measure', 'FuzzEn');      % fuzzy entropy
EEG = ascent_compute(EEG, 'measure', 'ExSEnt');      % extrema-segmented entropy (durations, amplitudes, joint)
EEG = ascent_compute(EEG, 'measure', 'FracDim');     % fractal dimension (box-counting)
EEG = ascent_compute(EEG, 'measure', 'HigFracDim');  % Higuchi fractal dimension

EEG.ascent.SampEn.data                               % one value per channel
```

Parameters can be tuned with name-value pairs, for example `'tau', 1, 'm', 2, 'r', 0.15` for the entropy measures, or `'chanlist', {'Fz' 'Cz' 'Pz'}` to select channels.

### Temporal structure beyond the spectrum

```matlab
% Long-range temporal correlations of theta, alpha and beta amplitude (continuous data, 2 min or more)
EEG = ascent_compute(EEG, 'measure', 'EnvDFA', 'dfabands', [4 8; 8 13; 13 30], 'surrogates', 19);
EEG.ascent.EnvDFA.data.exponent                      % channels x bands
EEG.ascent.EnvDFA.data.cv                            % SD/mean of the envelope

% How different the signal looks when played backwards
EEG = ascent_compute(EEG, 'measure', 'Irreversibility', 'irrevlags', [4 20 40], 'surrogates', 19);
EEG.ascent.Irreversibility.data.ordinal              % channels x lags (ms)
EEG.ascent.Irreversibility.data.moment
```

EnvDFA describes how the amplitude of a rhythm fluctuates over seconds to tens of seconds: an exponent of 0.5 means uncorrelated fluctuations, 0.5 to 1 long-range temporal correlations. These are compatible with critical dynamics but do not demonstrate them. The exponent is fitted from 16 cycles of the band's lowest frequency to 30 s or 10% of the data, whichever is less, and is NaN, with a warning, for the bands left with fewer than 4 window lengths (theta on the 75-s sample dataset): a band needs about 320/f s of continuous data. The band-pass filters are short (two cycles of the lowest frequency, as published), so neighbouring frequencies leak in: in eyes-closed data the beta envelope can follow alpha. The fluctuation curves are plotted with the range fitted: check that they are straight over it. Irreversibility is zero in theory for any stationary linear Gaussian signal, whatever its spectrum, but an estimate is always above zero, and blinks, heartbeats and muscle bursts are irreversible too.

Both measures should be compared with surrogates rather than with 0.5 or 0, and between recordings of equal length. On simulated linear signals (1/f with an alpha peak, 256 Hz), the alpha exponent averaged .56 at 2 min and .54 at 10 min, with a between-signal SD of .060 at 2 min, .036 at 5 min and .015 at 10 min, and the ordinal index at 20 ms went from .015 at 1 min to .005 at 5 min. With 19 surrogates, 1 to 9% of linear signals had p <= .05 (100 signals per case). The surrogate test detected an asymmetric alpha waveform in all 1-min signals, but a weak long-memory modulation of the amplitude in only 10% of 3-min signals with the alpha exponent: a single short recording has little power. Neither measure crosses boundary events, epoch limits or missing samples. Their settings are in Hz, s and ms; between 256 and 512 Hz the same signals gave close values, except the ordinal index at 4 ms, which was lower at 512 Hz.

### Attractor plots (delay embedding)

```matlab
% Clouds of x(t), x(t+tau), x(t+2 tau) at 4 and 25 ms, and the axis ratio of each cloud
EEG = ascent_compute(EEG, 'measure', 'Attractor', 'attractordelays', [4 25]);
EEG.ascent.Attractor.data.ratio                      % channels x delays

% Any signals, e.g. the same channel in two conditions (rotate the clouds with the mouse)
oz = @(E) E.data(strcmp({E.chanlocs.labels}, 'Oz'), :);
plot_Attractor({oz(EEG_closed), oz(EEG_open)}, EEG.srate, 'Labels', {'Oz, eyes closed', 'Oz, eyes open'});
```

Plotting a signal against delayed copies of itself draws a cloud whose shape changes with the brain state. Eagleman et al. (2018, 2019) summarized it by the ratio of the shortest to the longest axis of an ellipsoid around it, which fell at loss of consciousness under anaesthesia. ASCENT draws the clouds of the signals with the lowest, median and highest ratio, each beside a surrogate with the same power spectrum, and maps the ratio of the covariance ellipsoid (the enclosing ellipsoid of the papers rests on a few extreme points).

The covariance of the cloud is fixed by the autocorrelation of the signal at tau and 2 tau, so the ratio is a description of the power spectrum, not evidence of chaos or of an attractor. At 4 ms the cloud is flat when slow activity dominates and rounder with fast activity, including muscle; at 25 ms (a quarter of an alpha cycle) alpha draws loops. On 40 eyes-closed and eyes-open recordings (enclosing ellipsoid, 4 ms, 8 channels), the ratio separated the two conditions only through the spectrum: their surrogates differed as much, and data minus surrogates did not differ between conditions (dz = -.03). The surrogate test is therefore not informative for this measure (ASCENT warns), and the clouds are best read as a picture of the dynamics. Whatever a cloud shares with its surrogate comes from the spectrum. Its sign and scale do not matter for independent components (the cloud turns over, the ratio is unchanged).

Sample dataset: flattest clouds over posterior sites (alpha), roundest over temporal sites (T8, FC5).

<img alt="Attractor clouds" src="img/fig_attractor_clouds.png" width="85%" />

### Aperiodic activity (1/f)

```matlab
% Exponent and offset of the power spectrum (specparam algorithm), alpha power before
% and after removing the aperiodic component, and the same over time (sliding windows)
EEG = ascent_compute(EEG, 'measure', 'Aperiodic', 'timeResolved', true);

EEG.ascent.Aperiodic.data.exponent                   % one value per channel
EEG.ascent.Aperiodic.data.offset
EEG.ascent.Aperiodic.data.exp_slid                   % channels x time windows
```

Left: exponent and offset topographies, their correlation across channels, raw and aperiodic-corrected PSD, and alpha power before and after correction. Right: time-resolved spectrograms, exponent, and offset.

<img alt="Aperiodic on channels" src="img/fig4_aperiodic_channels.png" width="85%" />

Alpha power is saved under two rules for removing the aperiodic background b, the fitted 1/f power in `'alphaband'` (`alpha_bg`): subtracted, `alpha_osc` = total - b in µV²/Hz, and divided, `alpha_div` = `alpha_osc`./b. The corrected PSD (`psd_corrected`) is the PSD divided by the background: total/b, or 1 + a/b, at each frequency. With a coupling exponent λ, periodic power is ln a - λ ln b: λ = 0 is the subtraction (as in IRASA) and λ = 1 the division (as in specparam's peak heights and dB baselines). The two rules can give group effects of opposite sign, and `ascent_lambda_curve` tests whether they do. From ln a and ln b per subject (paired differences between two conditions, or values with a predictor between subjects), it returns the effect at λ = 0 and λ = 1, the crossover λ* = s_a/s_b where the effect changes sign, with a bootstrap interval, and the placement of λ*: inside [0, 1] when the 90% intervals of the two end effects both exclude zero with opposite signs (the sign depends on the rule), outside when they have the same sign, undetermined otherwise. Signals with a ≤ 0 have no logarithm: ASCENT prints and saves their share (`alpha_nonpos`) and never logs them, and `ascent_lambda_curve` stops on them unless `'dropna', true`, because leaving them out selects on the periodic estimate. λ is identified only across spectra whose background varies (subjects, conditions), not within one spectrum or one short window, so there is no time-resolved λ.

By default b comes from the specparam fit. `'apbackground', 'censored'` fits one power law instead, over 2-45 Hz with 6-16 Hz left out of every spectrum (`'bgfitrange'`, `'bgcensor'`; `[6 25]` also leaves out the alpha harmonic, as a check), by Whittle deviance, as in the OneOverF separation work (Cannard et al., in preparation; code at https://github.com/amisepa/oneoverf-separation). ASCENT gives the same numbers as its Python package to rounding (`tests/test_lambda_rules.m`). The exponent and offset that ASCENT reports and plots remain those of specparam. On ICs, a and b share the arbitrary scale of each IC: a/b and λ* can be compared across ICs, absolute a only within an IC. `ascent_group_analysis.m` runs the test on alpha between eyes closed and eyes open.

```matlab
% Alpha power under both rules, over a censored power-law background
EEG = ascent_compute(EEG, 'measure', 'Aperiodic', 'apbackground', 'censored');
EEG.ascent.Aperiodic.data.alpha_osc                  % subtracted (lambda = 0), µV²/Hz
EEG.ascent.Aperiodic.data.alpha_div                  % divided (lambda = 1)

% Across subjects: a and b of one channel in conditions A and B, one value per subject
out = ascent_lambda_curve(log(aB) - log(aA), log(bB) - log(bA));
out.lam0, out.lam1                                   % effect and 95% interval at lambda = 0 and 1
out.lam_star, out.ci, out.placement                  % crossover, its interval, 'inside'/'outside'/'undetermined'
```

### Multiscale measures

```matlab
EEG = ascent_compute(EEG, 'measure', 'MSE',   'coarsing', 'mean', 'num_scales', 30);  % multiscale entropy
EEG = ascent_compute(EEG, 'measure', 'mMSE',  'num_scales', 30);  % modified MSE (low-pass; 'filter_mode', 'narrowband' for the band-pass check)
EEG = ascent_compute(EEG, 'measure', 'MFE',   'coarsing', 'mean', 'num_scales', 30);  % multiscale fuzzy entropy

% Refined composite multiscale fuzzy entropy, with mean and standard deviation
% coarse-graining (scales 2-50)
EEG = ascent_compute(EEG, 'measure', 'RCMFE', 'coarsing', 'mean', 'num_scales', 50);
EEG = ascent_compute(EEG, 'measure', 'RCMFE', 'coarsing', 'std',  'num_scales', 50);

EEG.ascent.RCMFE.data                                % channels x scales
EEG.ascent.RCMFE.scales
```

The figure shows the entropy of each channel at each scale, its scalp topography over the cluster's scales, and the cluster's mean entropy across scales. The cluster (the scales whose mean over channels is in the top quarter, and the channels whose entropy over those scales exceeds the 75th percentile) is marked in the margins only, so that the heatmap shows the data unchanged: a bar above it spans the cluster's scales, and a tick beside each row marks its channels. Top: mean coarse-graining. Bottom: standard deviation coarse-graining.

<img alt="RCMFE on channels" src="img/fig2_rcmfe_channels.png" width="70%" />

The cluster threshold can be changed when plotting again, e.g. `ascent_plot(EEG.ascent.RCMFE.data, EEG.chanlocs, 'RCMFE', EEG.ascent.RCMFE.scales, 'ClusterThresh', 0.9)`.

### Independent components and dipoles

Entropy depends on the power spectrum: slow, high-power activity such as alpha and the 1/f slope lowers it (Kosciessa et al., 2020; Courtiol et al., 2016). Every entropy and fractal measure therefore saves, next to its result, the aperiodic exponent and offset, the alpha power and the log power in five bands (delta to gamma) of the same signals in `EEG.ascent.<measure>.covariates`, so that a group analysis can test entropy with them as covariates. Alpha and the aperiodic fit alone can leave much of the spectral share of an effect; the five bands control more. A covariate can also enlarge an effect, so report results with and without it. The alpha power above the fit (`alpha_osc`) subtracts the fitted background (`alpha_bg`); dividing by it instead (`alpha_div`) can give effects of the opposite sign, and `log10(alpha_raw)` and `log10(alpha_bg)` together control alpha under either rule. The covariates also hold `alpha_div` (`alpha_osc./alpha_bg`) and follow `'apbackground'`. On ICs, offset and alpha power depend on the arbitrary scale of each IC, so compare them within an IC only. This adds the time of one aperiodic fit to each computation (`'spectralcovariates', false` to skip). To test whether a result reflects more than the spectrum, `'surrogates', 19` (or more) also computes the measure on spectrum-preserving surrogates and saves, in `EEG.ascent.<measure>.surrogates`, the surrogate mean and SD, the original minus the surrogate mean, a z-score and a rank p-value per channel and scale. This costs one computation of the measure per surrogate. By default each signal is rank-transformed to a Gaussian distribution and phase-randomized with the same phases for all signals, on a segment whose ends match (Theiler et al., 1992; Prichard & Theiler, 1994), so that the test is about the dynamics and not the amplitude distribution. On simulated signals (100 per case, SampEn, 19 surrogates) this rejected 5-6% of linear signals, Gaussian or distorted, and 100% of a noisy chaotic map; plain phase randomization (`'surrogatemethod', 'phase'`) rejected all distorted linear signals, and IAAFT (`'iaaft'`; Schreiber & Schmitz, 1996) 20% of Gaussian and all distorted ones. The p-value ranks the original's distance from the mean of all N+1 values, which is exact when the null hypothesis holds. Multiscale figures can label each scale with the frequencies it keeps (`'scalefreq', true`). This is on by default for mMSE, where a filter sets them. With mean or median coarse-graining the labels are approximate, because averaging is a weak filter, and ASCENT says so; SD and variance coarse-graining have no frequency mapping. In all cases the entropy at a scale depends on all the power it keeps, not only on the labeled upper limit.

Any measure can be computed on the independent components (ICs) instead of the scalp channels with `'domain', 'ica'`. The topography shows at each channel the average of the IC values, weighted by the absolute scalp maps of the ICs (each scaled to the same size), so that it does not depend on the arbitrary sign and scale of the ICs. It is smooth: use the dipoles or the IC values for localization. Versions up to 2.3 multiplied the values by the mixing matrix instead (as in Figures 3 and 5 of the paper): those maps change with the sign of the ICs and should not be interpreted. When the dataset has ICLabel classifications, the ICs classified as brain are marked with a dot. When it has dipole fits (DIPFIT), every measure except the multivariate ones adds a figure with the equivalent dipoles of the dipolar ICs (residual variance < 15%) located inside the brain on the MNI template: color shows the value of each IC (its mean across scales for multiscale measures, the exponent for the aperiodic fit), size the goodness of fit, and shape the ICLabel class (circles: brain; squares: other classes). Each dipole is labeled with its region in the AAL atlas, and the table of ICLabel classes, residual variances and regions is printed and saved in `EEG.ascent.<measure>.ic_info`. ASCENT also warns when the channel locations are not coregistered with the MNI head model (e.g., EEGLAB coordinates used with an identity transform).

```matlab
EEG = ascent_compute(EEG, 'measure', 'RCMFE', 'domain', 'ica', 'coarsing', 'std', 'num_scales', 30);
EEG = ascent_compute(EEG, 'measure', 'Aperiodic', 'domain', 'ica', 'timeResolved', true);
```

<img alt="RCMFE on ICs" src="img/fig3_rcmfe_ics_dipoles.png" width="70%" />

<img alt="Aperiodic on ICs" src="img/fig5_aperiodic_ics.png" width="85%" />

### Multivariate measures

These are computed jointly over the selected channels and can be very long with many channels, so we recommend using them on a few channels, regions of interest, or components:

```matlab
EEG = ascent_compute(EEG, 'measure', 'mvFuzzEn', 'chanlist', {'Fz' 'Cz' 'Pz' 'Oz'});
EEG = ascent_compute(EEG, 'measure', 'RCmvMFE',  'chanlist', {'Fz' 'Cz' 'Pz' 'Oz'}, 'coarsing', 'std', 'num_scales', 10);
```

### Sampling rate and data length

Entropy and fractal values depend on the sampling rate, because tau, Higuchi's intervals and the multiscale scales are counted in samples. On simulated EEG, the same settings at 512 or 1024 Hz moved the entropy and fractal measures by a median 1 to 5 between-subject SDs from their value at 256 Hz; the aperiodic fit was not affected. Compare data recorded at one rate. To pool datasets recorded at different rates, low-pass all of them below the anti-alias corner of the lowest rate and resample them to one rate (`pop_resample`): on band-limited data this gave the same values as data recorded at that rate. `'timebase', 256` counts lags, intervals and scales as at 256 Hz instead, and `'timescales'` gives the multiscale scales in seconds (e.g., `(2:30)/256`; multiscale measures only). They came close to the 256-Hz values at 512 and 1024 Hz for MFE, CMFE, RCMFE with mean coarse-graining, RCmvMFE, mvFuzzEn (`'timebase'`) and HigFracDim (`'timebase'`), and at 512 Hz only for mMSE. They were approximate at 250, 500 and 1000 Hz, and no substitute for resampling with MSE, RCMFE with SD coarse-graining, ExSEnt or FracDim; SampEn and FuzzEn were not assessed with them. ASCENT warns once per rate and session when the data are not at 256 Hz, except in the cases where these options came close.

Short data give unreliable values. On 40 eyes-closed recordings, the lower bound of the 95% CI of split-half reliability (ICC) reached .75 with 20 s of data for SampEn, FuzzEn, HigFracDim, mvFuzzEn, the aperiodic fit and scale 2 of the multiscale measures, while ExSEnt (HA and HDA) stayed below .7 at every length. MSE needed 30 s at scale 5, the coarse scales of MFE, CMFE and RCMFE reached an ICC of about .8 (lower bound about .7) at 30 s, and mMSE stayed below .5 from scale 10 at 30 s. On simulated EEG, MSE and mMSE needed about 900 to 1500 samples per coarse-grained series (Grandy et al., 2016, advise 900 for m = 2), while the fuzzy measures needed far fewer. Box-counting FD was unreliable at every length and changes with the length itself, so compare it only between signals of equal length. ASCENT warns below 20 s, for MSE from scale 5 below 30 s, and for MSE and mMSE from the first scale whose coarse-grained series has fewer than 30^m samples. Use the same length in every condition.

### Epoched data and boundary events

Epochs, and the segments between boundary events, are not joined. Entropy templates, coarse-graining windows and mMSE filters stay within one epoch, and the match counts of all epochs are pooled before the logarithm (Grandy et al., 2016): one value per signal for the whole set of epochs, which does not depend on their order. The PSD and the aperiodic fit average the Welch windows that fit in an epoch (set `'winSec'` to at most the epoch length: otherwise the entropy measures have no spectral covariates, with a warning, and Aperiodic stops), Higuchi averages its curve lengths over epochs, and EnvDFA, Irreversibility and Attractor never cross a limit. ExSEnt, FracDim, mvFuzzEn, RCmvMFE, the time-resolved mMSE and the sliding-window aperiodic fit still join them, with a warning. Surrogates are also made from the joined epochs, so they carry the jumps between epochs that the measure on the original never crosses: ASCENT warns, and the test should be read with caution on epoched data. To compare conditions, or pre- and post-stimulus periods, select those epochs or that time range (`pop_selectevent`, `pop_select`) and run the measure on each, with the same number of epochs and the same length. Each epoch of n samples gives n/s points at scale s, so short epochs limit the coarse scales. On the sample data cut into 25 epochs of 1 s, joining them instead changed SampEn by .006 and RCMFE by up to .03 (between-channel SDs .28 and .10); joins matter more with many short epochs, offsets between epochs and the mMSE filters.

## Please cite

Cannard, C., & Delorme, A. (2026). Introducing the "ASCENT" EEGLAB Plugin: Aperiodic Signal Complexity Estimation for Neurophysiological Time Series. *Entropy*, 28(12), 1301. https://doi.org/10.3390/e28121301

Please also cite the papers of the methods you use (see References below).

## Main results (eyes closed vs eyes open, N = 40)

In the paper, we computed these measures on 64-channel BioSemi recordings of 40 participants at rest with eyes closed (EC) and eyes open (EO), and compared the two conditions with paired permutation t-tests (2,000 permutations) and cluster-based correction for the family-wise error (p < 0.05). The script is provided (`ascent_group_analysis.m`).

Single-scale measures (t-values; channels outside significant clusters are masked):

<img alt="Single-scale measures" src="img/fig6_uniscale_group.png" width="85%" />

Multiscale measures, with standard deviation coarse-graining:

<img alt="Multiscale, SD coarse-graining" src="img/fig8_multiscale_sd_group.png" width="70%" />

and with mean coarse-graining:

<img alt="Multiscale, mean coarse-graining" src="img/fig9_multiscale_mean_group.png" width="70%" />

Power spectral density, raw (first) and divided by the aperiodic fit (second):

<img alt="PSD, raw" src="img/fig10_psd_raw_group.png" width="70%" />

<img alt="PSD, aperiodic-corrected" src="img/fig11_psd_corrected_group.png" width="70%" />

## References

- Ahmed, M. U., & Mandic, D. P. (2011). Multivariate multiscale entropy: A tool for complexity analysis of multichannel data. *Physical Review E*, 84, 061918.
- Azami, H., & Escudero, J. (2017). Refined composite multivariate generalized multiscale fuzzy entropy: A tool for complexity analysis of multichannel signals. *Physica A*, 465, 261-276.
- Azami, H., & Escudero, J. (2018). Coarse-graining approaches in univariate multiscale sample and dispersion entropy. *Entropy*, 20, 138.
- Azami, H., Fernández, A., & Escudero, J. (2017). Refined multiscale fuzzy entropy based on standard deviation for biomedical signal analysis. *Medical & Biological Engineering & Computing*, 55, 2037-2052.
- Azami, H., Smith, K., & Escudero, J. (2016). MEMD-enhanced multivariate fuzzy entropy for the evaluation of complexity in biomedical signals. *Proceedings of the 38th Annual International Conference of the IEEE EMBC*, 3761-3764.
- Cannard, C., Wahbeh, H., & Delorme, A. (2021). Validating the wearable MUSE headset for EEG spectral analysis and frontal alpha asymmetry. *IEEE International Conference on Bioinformatics and Biomedicine (BIBM)*, 3603-3610. (Source of the sample and group datasets.)
- Cannard, C., et al. (in preparation). Narrowband power effects in the brain depend on how broadband power is removed.
- Chen, W., Zhuang, J., Yu, W., & Wang, Z. (2009). Measuring complexity using FuzzyEn, ApEn, and SampEn. *Medical Engineering & Physics*, 31, 61-68.
- Costa, M. D., & Goldberger, A. L. (2015). Generalized multiscale entropy analysis: Application to quantifying the complex volatility of human heartbeat time series. *Entropy*, 17, 1197-1203.
- Costa, M., Goldberger, A. L., & Peng, C.-K. (2002). Multiscale entropy analysis of complex physiologic time series. *Physical Review Letters*, 89, 068102.
- Courtiol, J., Perdikis, D., Petkoski, S., Müller, V., Huys, R., Sleimen-Malkoun, R., & Jirsa, V. K. (2016). The multiscale entropy: Guidelines for use and interpretation in brain signal analysis. *Journal of Neuroscience Methods*, 273, 175-190.
- Delorme, A., & Makeig, S. (2004). EEGLAB: An open source toolbox for analysis of single-trial EEG dynamics including independent component analysis. *Journal of Neuroscience Methods*, 134, 9-21.
- Diachenko, M., Sharma, A., Smit, D. J. A., Mansvelder, H. D., Bruining, H., de Geus, E., Avramiea, A.-E., & Linkenkaer-Hansen, K. (2024). Functional excitation-inhibition ratio indicates near-critical oscillations across frequencies. *Imaging Neuroscience*, 2, imag-2-00318. https://doi.org/10.1162/imag_a_00318
- Donoghue, T., Haller, M., Peterson, E. J., et al. (2020). Parameterizing neural power spectra into periodic and aperiodic components. *Nature Neuroscience*, 23, 1655-1665.
- Eagleman, S. L., Vaughn, D. A., Drover, D. R., Drover, C. M., Cohen, M. S., Ouellette, N. T., & MacIver, M. B. (2018). Do complexity measures of frontal EEG distinguish loss of consciousness in geriatric patients under anesthesia? *Frontiers in Neuroscience*, 12, 645. https://doi.org/10.3389/fnins.2018.00645
- Eagleman, S. L., Chander, D., Reynolds, C., Ouellette, N. T., & MacIver, M. B. (2019). Nonlinear dynamics captures brain states at different levels of consciousness in patients anesthetized with propofol. *PLoS ONE*, 14(10), e0223921. https://doi.org/10.1371/journal.pone.0223921
- Esteller, R., Vachtsevanos, G., Echauz, J., & Litt, B. (2001). A comparison of waveform fractal dimension algorithms. *IEEE Transactions on Circuits and Systems I*, 48, 177-183.
- Flood, M. W., & Grimm, B. (2021). EntropyHub: An open-source toolkit for entropic time series analysis. *PLoS ONE*, 16, e0259448.
- Grandy, T. H., Garrett, D. D., Schmiedek, F., & Werkle-Bergner, M. (2016). On the estimation of brain signal entropy from sparse neuroimaging data. *Scientific Reports*, 6, 23073.
- Hardstone, R., Poil, S.-S., Schiavone, G., et al. (2012). Detrended fluctuation analysis: A scale-free view on neuronal oscillations. *Frontiers in Physiology*, 3, 450.
- Higuchi, T. (1988). Approach to an irregular time series on the basis of the fractal theory. *Physica D*, 31, 277-283.
- Kamali, S., Baroni, F., & Varona, P. (2026). ExSEnt: Extrema-segmented entropy analysis of time series. *Nonlinear Dynamics*, 114, 980.
- Kloosterman, N. A., Kosciessa, J. Q., Lindenberger, U., Fahrenfort, J. J., & Garrett, D. D. (2020). Boosts in brain signal variability track liberal shifts in decision bias. *eLife*, 9, e54201.
- Kosciessa, J. Q., Kloosterman, N. A., & Garrett, D. D. (2020). Standard multiscale entropy reflects neural dynamics at mismatched temporal scales: What's signal irregularity got to do with it? *PLoS Computational Biology*, 16, e1007885.
- Linkenkaer-Hansen, K., Nikouline, V. V., Palva, J. M., & Ilmoniemi, R. J. (2001). Long-range temporal correlations and scaling behavior in human brain oscillations. *Journal of Neuroscience*, 21, 1370-1377.
- Prichard, D., & Theiler, J. (1994). Generating surrogate data for time series with several simultaneously measured variables. *Physical Review Letters*, 73, 951-954.
- Richman, J. S., & Moorman, J. R. (2000). Physiological time-series analysis using approximate entropy and sample entropy. *American Journal of Physiology - Heart and Circulatory Physiology*, 278, H2039-H2049.
- Schreiber, T., & Schmitz, A. (1996). Improved surrogate data for nonlinearity tests. *Physical Review Letters*, 77, 635-638.
- Theiler, J., Eubank, S., Longtin, A., Galdrikian, B., & Farmer, J. D. (1992). Testing for nonlinearity in time series: The method of surrogate data. *Physica D*, 58, 77-94.
- Wilson, L. E., da Silva Castanheira, J., & Baillet, S. (2022). Time-resolved parameterization of aperiodic and periodic brain activity. *eLife*, 11, e77348.
- Wu, S.-D., Wu, C.-W., Lin, S.-G., Wang, C.-C., & Lee, K.-Y. (2013). Time series analysis using composite multiscale entropy. *Entropy*, 15, 1069-1084.
- Zanin, M., Güntekin, B., Aktürk, T., Hanoğlu, L., & Papo, D. (2020). Time irreversibility of resting-state activity in the healthy brain and pathology. *Frontiers in Physiology*, 10, 1619.

## Author and license

ASCENT is developed by Cedric Cannard. Copyright (C) 2021-2026 Cedric Cannard. It is free software released under the GNU General Public License v3 or later (see [LICENSE](LICENSE)). Functions included from EntropyHub keep their Apache License 2.0 notice.
