function [measType, chanlist, tau, m, coarseType, nScales, extraParams, n, vis, parallelComp, progressTrack, dataDomain, EEG] = ascent_compute_gui(EEG)
% ascent_compute_gui - EEGLAB GUIs for ascent_compute parameter entry.
%
% Called internally by ascent_get_params. Not intended for direct use.
%
% Spawns 1 or 2 GUIs depending on the selected measure:
%   GUI #1 (always)     : measure, data domain, channels, vis/progress/parallel
%   GUI #2a (entropy)   : tau, m  (SampEn, ExSEnt, FracDim, HigFracDim)
%   GUI #2b (MS/fuzzy)  : tau, m, coarse-graining, scale factors, fuzzy power
%   GUI #2d (EnvDFA, Irreversibility, Attractor) : frequency bands, or lags in ms
%   GUI #2c (Aperiodic) : PSD settings, aperiodic fitting, correction toggle,
%                         time-resolved toggle, background under the alpha power
%                         (specparam model or censored power law)
%
% X / Cancel on any GUI aborts and returns measType = [].
%
% OUTPUTS:
%   measType      - selected measure string
%   chanlist      - cell array of channel labels (or all channels)
%   tau           - time lag
%   m             - embedding dimension
%   coarseType    - coarse-graining method string (multiscale only, else [])
%   nScales       - number of scale factors      (multiscale only, else [])
%   extraParams   - struct of aperiodic settings (Aperiodic), .dfaBands (EnvDFA),
%                   .irrevLags (Irreversibility), .attractorDelays (Attractor), else []
%   n             - fuzzy power                  (fuzzy measures only, else [])
%   vis           - logical, visualize outputs
%   parallelComp  - logical, use parallel computing
%   progressTrack - logical, track progress in console
%   dataDomain    - 'channel' (scalp channels) or 'ica' (independent components)
%   EEG           - the dataset: the input, or the one loaded in GUI #1 (its
%                   Data row loads a dataset or the sample dataset, as in
%                   BrainBeats, so the window also opens with no dataset loaded)
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

% Default outputs
chanlist = []; tau = []; m = [];
coarseType = []; nScales = []; extraParams = []; n = [];
vis = true; parallelComp = true; progressTrack = true;
dataDomain = 'channel';

if nargin < 1 || isempty(EEG) || ~isfield(EEG,'data') || isempty(EEG.data)
    EEG = [];   % EEGLAB's empty set: GUI #1 offers to load one
end

% ---------------------------
% GUI #1 - all measures
% ---------------------------
meas = {'Aperiodic' 'SampEn' 'FuzzEn' 'ExSEnt' 'FracDim' 'HigFracDim' ...
        'EnvDFA' 'Irreversibility' 'Attractor' 'MSE' 'mMSE' 'MFE' 'RCMFE' 'mvFuzzEn' 'RCmvMFE'};

domains = {'Scalp channels' 'ICA components'};

setappdata(0, 'ascent_gui1_cancel', 0);
oldCloseFcn = get(0, 'DefaultFigureCloseRequestFcn');
set(0, 'DefaultFigureCloseRequestFcn', "setappdata(0,'ascent_gui1_cancel',1); delete(gcbf);");

% Channel selection is meaningless on ICs: grey out the edit box and its '...'
% button when the ICA domain is picked (all ICs are used). The pushbutton
% filter on '...' keeps inputgui's own OK/Cancel/Help buttons out of the set.
domainCallback = [ ...
    'dmVal = get(gcbo,''value''); ' ...
    'hEd = findobj(gcbf,''style'',''edit''); ' ...
    'hPb = findobj(gcbf,''style'',''pushbutton''); ' ...
    'hPb = hPb(arrayfun(@(h) strcmp(get(h,''string''),''...''),hPb)); ' ...
    'if dmVal == 2, set([hEd(:); hPb(:)],''enable'',''off''); ' ...
    'else, set([hEd(:); hPb(:)],''enable'',''on''); end' ];

uigeom   = { [0.25 0.75] [0.5 0.25 0.25] [1] [0.5 0.5] [0.5 0.5] [0.5 0.35 0.15] [0.34 0.33 0.33] };
geomvert = [ 2 1 0.5 1 1 1 1 ];   % two-line dataset description

% Data row (ascent_gui_data widens the window, adds the header band above it and
% fills the dataset description). supergui shrinks each text control to the
% height of its string, so the description starts with two lines (an empty one
% would be left with no height). Text and pushbuttons give no entry in
% inputgui's result, so the numbering of the entries parsed below does not change
uilist = {
    {'style' 'text'      'string' {'Dataset:' ' '}             'fontweight' 'bold'}
    {'style' 'text'      'string' {'No dataset loaded.' 'Load one, or the sample dataset.'} ...
     'tag' 'ascent_data' 'fontweight' 'bold'}
    {}
    {'style' 'pushbutton' 'string' 'Load dataset...' 'callback' "ascent_gui_data(gcbf,'load')"}
    {'style' 'pushbutton' 'string' 'Sample dataset'  'callback' "ascent_gui_data(gcbf,'sample')"}
    {}

    {'style' 'text'      'string' 'Measure to compute:'        'fontweight' 'bold'}   % 1
    {'style' 'popupmenu' 'string' meas 'value' find(strcmp(meas,'RCMFE'))}            % 2 (default RCMFE)

    {'style' 'text'      'string' 'Data to use:'               'fontweight' 'bold'}   % 3
    {'style' 'popupmenu' 'string' domains 'value' 1 'callback' domainCallback}        % 4

    {'style' 'text'      'string' 'M/EEG channels selection:'  'fontweight' 'bold'}   % 5
    {'style' 'edit'      'string' ''}                                                  % 6
    {'style' 'pushbutton' 'string' '...' 'enable' 'on' ...
     'callback' "tmpEEG=get(gcbf,'userdata'); " + ...
                "if isempty(tmpEEG), errordlg('Load a dataset first.','ASCENT'); else, " + ...
                "tmpchanlocs=tmpEEG.chanlocs; " + ...
                "[tmp,tmpval]=pop_chansel({tmpchanlocs.labels},'withindex','on'); " + ...
                "set(findobj(gcbf,'style','edit'),'string',tmpval); end; " + ...
                "clear tmp tmpEEG tmpchanlocs tmpval" }                                % 7

    {'style' 'checkbox'  'string' 'Visualize outputs'  'value' 1 'fontweight' 'bold'} % 8
    {'style' 'checkbox'  'string' 'Track progress'     'value' 1 'fontweight' 'bold'} % 9
    {'style' 'checkbox'  'string' 'Parallel computing' 'value' 1 'fontweight' 'bold'} % 10
    };

% OK without a dataset: say so and show the window again
while true
    [param, EEG] = inputgui('geometry', uigeom, 'geomvert', geomvert, 'uilist', uilist, ...
        'helpcom', 'pophelp(''ascent_compute'')', 'title', 'Ascent EEGLAB plugin', ...
        'userdata', EEG, 'eval', 'ascent_gui_data(fig,''init'')');
    if isempty(param) || ~isempty(EEG), break; end
    uiwait(errordlg('Load a dataset, or the sample dataset, before pressing OK.', 'ASCENT'));
end

set(0, 'DefaultFigureCloseRequestFcn', oldCloseFcn);

if isempty(param)
    measType = [];
    return;
end

% Parse GUI #1 - only interactive controls produce entries (text labels and the
% '...' pushbutton do not), hence: 1=measure 2=domain 3=chanlist 4..6=checkboxes
measType = meas{param{1}};

if param{2} == 2
    dataDomain = 'ica';
else
    dataDomain = 'channel';
end

if ~isempty(param{3})
    % Labels separated by spaces or commas; quoted when picked from the list
    % (so that a label can contain spaces)
    tok = regexp(char(param{3}), '''([^'']+)''|([^,\s]+)', 'tokens');
    chanlist = cellfun(@(t) strjoin(t, ''), tok, 'UniformOutput', false)';
else
    chanlist = {EEG.chanlocs.labels}';
end

vis           = logical(param{4});
progressTrack = logical(param{5});
parallelComp  = logical(param{6});

% ---------------------------
% GUI #2b - multiscale / fuzzy measures (includes tau and m)
% ---------------------------
isMS = contains(lower(measType), {'mse','mmse','mfe','cmfe','rcmfe','rcmvmfe'});
isFZ = contains(lower(measType), {'fuzzen','mfe','rcmfe','rcmvmfe'});

if isMS || isFZ

    if isMS, enMS = 'on'; else, enMS = 'off'; end
    if isFZ, enFZ = 'on'; else, enFZ = 'off'; end

    cTypes = {'Mean' 'Median' 'Std' 'Variance'};

    uigeom2 = { [0.5 0.5] [1] [0.5 0.5] [1] [0.5 0.5] [1] [0.5 0.5] [1] [0.5 0.5] };

    uilist2 = {
        {'style' 'text' 'string' 'Time lag (tau):'          'fontweight' 'bold'}  % 1
        {'style' 'edit' 'string' '1'}                                              % 2
        {}                                                                         % 3
        {'style' 'text' 'string' 'Embedding dimension (m):' 'fontweight' 'bold'}  % 4
        {'style' 'edit' 'string' '2'}                                              % 5
        {}                                                                         % 6
        {'style' 'text'      'string' 'Coarse graining method:' 'fontweight' 'bold' 'enable' enMS}   % 7
        {'style' 'popupmenu' 'string' cTypes 'value' 1                             'enable' enMS}    % 8
        {}                                                                         % 9
        {'style' 'text'      'string' 'Number of scale factors:' 'fontweight' 'bold' 'enable' enMS}  % 10
        {'style' 'edit'      'string' '30'                                         'enable' enMS}    % 11
        {}                                                                         % 12
        {'style' 'text'      'string' 'Fuzzy power:'             'fontweight' 'bold' 'enable' enFZ}  % 13
        {'style' 'edit'      'string' '2'                                          'enable' enFZ}    % 14
        };

    param2 = inputgui(uigeom2, uilist2, 'pophelp(''ascent_compute'')', 'Ascent EEGLAB plugin', EEG);

    if isempty(param2)
        measType = [];
        return;
    end

    % Fixed-position parse (inputgui returns all fields regardless of enable state)
    tau = str2double(param2{1});
    m   = str2double(param2{2});

    if isMS
        coarseType = cTypes{param2{3}};
        if contains(lower(coarseType), 'var'), coarseType = 'var'; end
        nScales = str2double(param2{4});
    else
        coarseType = []; nScales = [];
    end

    if isFZ
        n = str2double(param2{5});
    else
        n = [];
    end

    return;
end

% GUI #2a - tau and m only (SampEn, ExSEnt)
% FracDim and HigFracDim require no parameter GUI
if any(strcmpi(measType, {'SampEn', 'ExSEnt'}))

    uigeom_tm = { [0.5 0.5] [1] [0.5 0.5] };
    uilist_tm = {
        {'style' 'text' 'string' 'Time lag (tau):'          'fontweight' 'bold'}
        {'style' 'edit' 'string' '1'}
        {}
        {'style' 'text' 'string' 'Embedding dimension (m):' 'fontweight' 'bold'}
        {'style' 'edit' 'string' '2'}
        };
    param_tm = inputgui(uigeom_tm, uilist_tm, 'pophelp(''ascent_compute'')', 'Ascent EEGLAB plugin', EEG);
    if isempty(param_tm)
        measType = [];
        return;
    end
    tau = str2double(param_tm{1});
    m   = str2double(param_tm{2});
end

coarseType = []; nScales = []; n = []; extraParams = [];

% ---------------------------
% GUI #2d - EnvDFA, Irreversibility and Attractor
% ---------------------------
if any(strcmpi(measType, {'EnvDFA', 'Irreversibility', 'Attractor'}))
    isDFA = strcmpi(measType, 'EnvDFA');
    if isDFA, lab = 'Frequency bands (Hz), separated by semicolons:'; def = '4 8; 8 13; 13 30';
    elseif strcmpi(measType, 'Attractor'), lab = 'Delays (ms):';      def = '4 25';
    else,     lab = 'Time lags (ms):';                                def = '4 20 40';
    end
    while true
        param_t = inputgui({[0.6 0.4]}, {{'style' 'text' 'string' lab 'fontweight' 'bold'} ...
            {'style' 'edit' 'string' def}}, 'pophelp(''ascent_compute'')', 'Ascent EEGLAB plugin', EEG);
        if isempty(param_t)
            measType = [];
            return;
        end
        v = str2num(param_t{1}); %#ok<ST2NM>
        if ~isempty(v) && (~isDFA || size(v,2) == 2), break; end
        def = param_t{1};
        uiwait(errordlg('Enter numbers only, e.g. 8 13 (bands: two per row, rows separated by ;).', 'ASCENT'));
    end
    if isDFA, extraParams.dfaBands = v;
    elseif strcmpi(measType, 'Attractor'), extraParams.attractorDelays = v(:).';
    else, extraParams.irrevLags = v(:).';
    end
    return;
end

% ---------------------------
% GUI #2c - Aperiodic parameters (no tau/m needed)
% ---------------------------
if strcmpi(measType, 'Aperiodic')

    apModes  = {'Fixed (default)' 'Knee'};
    bgModes  = {'specparam model (default)' 'Censored power law'};

    % Callback on the mode popupmenu: the aperiodic correction is available
    % in both modes (knee mode uses the full Lorentzian model), so the
    % checkbox stays enabled regardless of mode selection.
    apModeCallback = [ ...
        'apVal = get(gcbo,''value''); ' ...
        'hCB = findobj(gcbf,''style'',''checkbox''); ' ...
        'correctCB = hCB(arrayfun(@(h) ~isempty(strfind(get(h,''string''),''Divide'')),hCB)); ' ...
        'set(correctCB,''enable'',''on''); ' ];

    uigeomAP = { [1] ...
                 [0.55 0.45] [0.55 0.45] ...
                 [1] [1] ...
                 [0.55 0.45] [0.55 0.45] [0.55 0.45] [0.55 0.45] [0.55 0.45] [0.55 0.45] ...
                 [1] [1] [1] ...
                 [1] [1] [1] ...
                 [1] [1] [0.55 0.45] [0.55 0.45] [0.55 0.45] };

    uilistAP = {
        % --- PSD settings ---
        {'style' 'text' 'string' 'PSD settings' 'fontweight' 'bold' 'fontsize' 12}

        {'style' 'text' 'string' 'Frequency range (Hz):'}
        {'style' 'edit' 'string' '1 40'}

        {'style' 'text' 'string' 'Window length (s):'}
        {'style' 'edit' 'string' '4'}

        % --- Aperiodic fitting ---
        {}
        {'style' 'text' 'string' 'Aperiodic fitting (classic fooof/specparam)' 'fontweight' 'bold' 'fontsize' 12}

        {'style' 'text' 'string' 'Aperiodic mode:'}
        {'style' 'popupmenu' 'string' apModes 'value' 1 'callback' apModeCallback}

        {'style' 'text' 'string' 'Fitting freq range (Hz):'}
        {'style' 'edit' 'string' '1 40'}

        {'style' 'text' 'string' 'Max peaks:'}
        {'style' 'edit' 'string' '3'}

        {'style' 'text' 'string' 'Min peak height:'}
        {'style' 'edit' 'string' '0.05'}

        {'style' 'text' 'string' 'Peak threshold:'}
        {'style' 'edit' 'string' '2.0'}

        {'style' 'text' 'string' 'Peak width limits (Hz):'}
        {'style' 'edit' 'string' '1 12'}

        % --- Correction ---
        {}
        {'style' 'text'     'string' 'Aperiodic correction' 'fontweight' 'bold' 'fontsize' 12}
        {'style' 'checkbox' 'string' 'Divide the PSD by the aperiodic background (ratio)' ...
         'value' 1 'fontweight' 'normal'}

        % --- Time-resolved ---
        {}
        {'style' 'text'     'string' 'Time-resolved aperiodic fit (SPRiNT)' 'fontweight' 'bold' 'fontsize' 12}
        {'style' 'checkbox' 'string' 'Compute' ...
         'value' 0 'fontweight' 'normal'}

        % --- Background under the alpha power (both rules are saved) ---
        {}
        {'style' 'text' 'string' 'Background under alpha power (subtracted and divided)' 'fontweight' 'bold' 'fontsize' 12}

        {'style' 'text' 'string' 'Background:'}
        {'style' 'popupmenu' 'string' bgModes 'value' 1}

        {'style' 'text' 'string' 'Censored fit range (Hz):'}
        {'style' 'edit' 'string' '2 45'}

        {'style' 'text' 'string' 'Left out of the fit (Hz):'}
        {'style' 'edit' 'string' '6 16' 'tooltipstring' '6 25 also leaves out the alpha harmonic (a check)'}
        };

    paramAP = inputgui(uigeomAP, uilistAP, 'pophelp(''ascent_compute'')', ...
                       'Ascent – Aperiodic settings', EEG);

    if isempty(paramAP)
        measType = [];
        return;
    end

    % Parse - positions match uilistAP control order (headers and spacers
    % do not produce output entries; only interactive controls do)
    psdFreqRange = str2num(paramAP{1});                         %#ok<ST2NM>
    winSec       = str2double(paramAP{2});
    apModeStr    = strtrim(strsplit(lower(apModes{paramAP{3}}), ' (')); apModeStr = apModeStr{1};
    fitFreqRange = str2num(paramAP{4});                         %#ok<ST2NM>
    maxPeaks     = str2double(paramAP{5});
    minPeakHt    = str2double(paramAP{6});
    peakThresh   = str2double(paramAP{7});
    peakWidths   = str2num(paramAP{8});                         %#ok<ST2NM>
    correctAP    = logical(paramAP{9});
    timeResolved = logical(paramAP{10});
    bgOpts       = {'specparam' 'censored'};
    apBackground = bgOpts{paramAP{11}};
    bgFitRange   = str2num(paramAP{12});                        %#ok<ST2NM>
    bgCensor     = str2num(paramAP{13});                        %#ok<ST2NM>

    % Pack into struct for ascent_get_params
    extraParams.freqRange            = psdFreqRange;
    extraParams.winSec               = winSec;
    extraParams.overlap              = 0.5;
    extraParams.window               = 'hann';
    extraParams.aperiodicMode        = apModeStr;
    extraParams.fitFreqRange         = fitFreqRange;
    extraParams.maxPeaks             = maxPeaks;
    extraParams.minPeakHeight        = minPeakHt;
    extraParams.peakThreshold        = peakThresh;
    extraParams.peakWidthLimits      = peakWidths;
    extraParams.correctAperiodic     = correctAP;
    extraParams.timeResolved         = timeResolved;
    extraParams.apBackground         = apBackground;
    extraParams.bgFitRange           = bgFitRange;
    extraParams.bgCensor             = bgCensor;
    extraParams.slidWinSec           = 2;
    extraParams.slidOverlap          = 0.5;
    extraParams.slidNAvg             = 5;
    extraParams.slidPeakWidthLimits  = [2 8];
    coarseType = []; nScales = []; n = [];
    return;
end

end