function assess_rate_and_length(part, varargin)
% assess_rate_and_length  How the sampling rate and the signal length change each
% measure: synthetic signals (simulate_eeg) and real EEG, through ascent_compute.
%
%   assess_rate_and_length('rate')      the same 30-s signals at 128 to 1024 Hz, in
%                                       four settings: 'samples' (the defaults),
%                                       'time' ('timebase', 256: lags, Higuchi
%                                       intervals and scales counted as at 256 Hz),
%                                       'resample' (resampled to 256 Hz first) and
%                                       'fixedN' (the defaults on 7680 samples, to
%                                       separate the rate from the number of samples);
%                                       each compared, signal by signal, with the
%                                       same signal at 256 Hz
%   assess_rate_and_length('length')    up to 4 non-overlapping segments of 2 to 60 s
%                                       of each signal at 256 Hz ('samples'), and of
%                                       2 to 30 s at 512 Hz ('time'), against the value
%                                       of the process: the mean over 16 longer signals
%                                       (180 s; 60 s at 512 Hz) made apart
%   assess_rate_and_length('real', 'RealData', folder)
%                                       real EEG (.set files, one recording each):
%                                       the between-subject SD of every measure (the
%                                       yardstick below), and split-half reliability
%                                       (ICC of two disjoint segments) from 2 to 30 s
%   assess_rate_and_length('summary')   CSV tables with the criteria below
%   assess_rate_and_length('pilot')     one signal per heaviest condition, for timing
%
%   Options:
%     'OutDir'      results, one file per condition and measure (default:
%                   simulations/ next to this file). A file is reused only when its
%                   settings, signals and code checksum match; failed measures are
%                   rerun unless 'RetryFailed' is false
%     'Workers'     parallel pool size (default 8)
%     'Measures'    labels to run (default all; see measure_table)
%     'N'           signals per synthetic condition (default 16)
%     'NMv'         signals for the multivariate measures, in datasets of 4 (default 32)
%     'NRef'        signals for the reference value of the length part (default 16;
%                   four times as many for the multivariate measures)
%     'CheckCode'   summary: use only result files made by the current code (default
%                   true)
%     'RealData'    folder of .set files for 'real'
%     'Channels'    channels used in 'real' (default F3 Fz F4 Cz P3 Pz P4 Oz)
%     'RetryFailed' (default true)
%
%   Synthetic signals (simulate_eeg, made at 2048 Hz and resampled):
%     alpha    1/f^1.5 with a 10-Hz alpha peak (linear, Gaussian)
%     exp1     1/f^1;   exp2   1/f^2
%     rossler  Rossler system at 10 Hz plus 1/f^1.5 noise (nonlinear)
%     white    white noise (length part only; known SampEn)
%   each either band-passed 1-45 Hz as in preprocessing ('_bp'), or high-passed at
%   1 Hz with a white floor meeting the 1/f spectrum at 60 Hz and an amplifier
%   low-pass at fs/5 ('_bb'). The same seed gives the same signal in both.
%   Every measure runs on alpha_bp and rossler_bp (and white, length part); the
%   costly ones (CMFE, RCMFE, RCMFE SD, mvFuzzEn, RCmvMFE: tier 2) skip the other
%   signals. Rates: 128 and 256 Hz ('samples'), 250 ('samples', 'time'), 500 and
%   1000 ('time', 'resample'), 512 and 1024 (all four). In the length part the
%   multivariate measures run at 256 Hz on segments up to 30 s against 60 s. Their
%   datasets mix 4 signals: by a random matrix per dataset in the rate part (the
%   same at every rate), by one fixed matrix in the length part, not at all for
%   real EEG. Aperiodic alpha_raw is compared in dB; alpha_osc (a difference of
%   powers) is left out.
%
%   Criteria, fixed before the results, in units of the between-subject SD of
%   the measure in real EEG (eyes closed, 256 Hz, 60 s, same settings):
%     rate-invariant  the 90% CI of the mean change from 256 Hz lies within
%                     +/-0.1 SD (two one-sided tests at .05)
%     minimum length  the shortest length from which every longer length has no
%                     undefined value, a 95% upper bound of |bias| below 0.1 SD and
%                     a 95% upper bound of the RMSE below 0.5 SD (the error of one
%                     recording is then at most half the spread between people:
%                     reliability about 0.8). Both bounds include the error of the
%                     reference value (Welch CI; joint bootstrap).
%     real EEG        the shortest length from which every longer length has a
%                     split-half ICC(A,1) whose 95% lower bound is at least 0.75
%                     (good reliability, Koo & Li 2016)
%
%   Needs EEGLAB on the path (eeglab nogui), with this folder and its functions/
%   ahead of any other copy of the plugin.
%
% Copyright (C) 2021-2026 Cedric Cannard. ASCENT EEGLAB plugin, GNU GPL v3 or later (see LICENSE).

o = inputParser;
o.addRequired('part', @(s) any(strcmpi(s, {'rate','length','real','summary','pilot'})));
o.addParameter('OutDir', fullfile(fileparts(mfilename('fullpath')), 'simulations'), @ischar);
o.addParameter('Workers', 8, @isscalar);
o.addParameter('Measures', {}, @iscell);
o.addParameter('N', 16, @isscalar);
o.addParameter('NRef', 16, @isscalar);
o.addParameter('NMv', 32, @isscalar);
o.addParameter('CheckCode', true, @islogical);
o.addParameter('RealData', '', @ischar);
o.addParameter('Channels', {'F3','Fz','F4','Cz','P3','Pz','P4','Oz'}, @iscell);
o.addParameter('RetryFailed', true, @islogical);
o.parse(part, varargin{:});
o = o.Results;
part = lower(part);
if ~exist(o.OutDir, 'dir'), mkdir(o.OutDir); end
M = measure_table();
if ~isempty(o.Measures), M = M(ismember(M(:,1), o.Measures), :); end
here = fileparts(mfilename('fullpath'));
if strcmp(part, 'summary'), summarize(o.OutDir, ifelse(o.CheckCode, code_checksum(here), '')); return, end

assert(startsWith(which('ascent_compute'), here) && startsWith(which('compute_MSE'), here), ...
    'ascent_compute and compute_MSE must come from %s (put it first on the path)', here);
o.code = code_checksum(here);
if isempty(gcp('nocreate')), parpool('Processes', o.Workers); end
switch part
    case 'rate',   run_rate(o, M, o.N, o.NMv);
    case 'length', run_length(o, M, o.N, o.NRef, o.NMv);
    case 'real',   run_real(o, M);
    case 'pilot'
        o.OutDir = fullfile(o.OutDir, 'pilot'); if ~exist(o.OutDir, 'dir'), mkdir(o.OutDir); end
        run_pilot(o, M);
end
end


%% ------------------------------------------------------------------ settings
function M = measure_table()
% label, ascent_compute measure, extra options, multivariate, tier (2: costly)
M = {
    'SampEn',       'SampEn',     {},                         false, 1
    'FuzzEn',       'FuzzEn',     {},                         false, 1
    'FuzzEnGlobal', 'FuzzEn',     {'fuzzy_mode', 'global'},   false, 1
    'ExSEnt',       'ExSEnt',     {},                         false, 1
    'HigFracDim',   'HigFracDim', {},                         false, 1
    'FracDim',      'FracDim',    {},                         false, 1
    'Aperiodic',    'Aperiodic',  {},                         false, 1
    'MSE',          'MSE',        {},                         false, 1
    'mMSE',         'mMSE',       {},                         false, 1
    'MFE',          'MFE',        {},                         false, 1
    'CMFE',         'CMFE',       {},                         false, 2
    'RCMFE',        'RCMFE',      {},                         false, 2
    'RCMFEsd',      'RCMFE',      {'coarsing', 'sd'},         false, 2
    'mvFuzzEn',     'mvFuzzEn',   {},                         true,  2
    'RCmvMFE',      'RCmvMFE',    {},                         true,  2
    };
end


function P = processes()
% name, simulate_eeg type, options, seed (shared by _bp and _bb), measure tiers
bp = {'Highpass', 1, 'Lowpass', 45};
bb = {'Highpass', 1, 'Floor', 60, 'AntiAlias', .2};
P = struct('name', {}, 'type', {}, 'args', {}, 'seed', {}, 'tiers', {});
P(end+1) = struct('name', 'alpha_bp',   'type', 'alpha',     'args', {[{'Exponent', 1.5}, bp]}, 'seed', 101, 'tiers', [1 2]);
P(end+1) = struct('name', 'alpha_bb',   'type', 'alpha',     'args', {[{'Exponent', 1.5}, bb]}, 'seed', 101, 'tiers', 1);
P(end+1) = struct('name', 'exp1_bp',    'type', 'aperiodic', 'args', {[{'Exponent', 1}, bp]},   'seed', 103, 'tiers', 1);
P(end+1) = struct('name', 'exp2_bp',    'type', 'aperiodic', 'args', {[{'Exponent', 2}, bp]},   'seed', 104, 'tiers', 1);
P(end+1) = struct('name', 'rossler_bp', 'type', 'rossler',   'args', {[{'Exponent', 1.5}, bp]}, 'seed', 102, 'tiers', [1 2]);
P(end+1) = struct('name', 'rossler_bb', 'type', 'rossler',   'args', {[{'Exponent', 1.5}, bb]}, 'seed', 102, 'tiers', 1);
P(end+1) = struct('name', 'white',      'type', 'white',     'args', {{}},                      'seed', 105, 'tiers', [1 2]);
end


%% ------------------------------------------------------------------ parts
function run_rate(o, M, N, NMv)
P = processes(); P = P(~strcmp({P.name}, 'white'));
% rate and the settings run there (256 Hz 'samples' is the reference)
plan = {128, {'samples'}; 250, {'samples', 'time'}; 256, {'samples'}; 500, {'time', 'resample'}; ...
        512, {'samples', 'time', 'resample', 'fixedN'}; 1000, {'time', 'resample'}; ...
        1024, {'samples', 'time', 'resample', 'fixedN'}};
rates = cell2mat(plan(:, 1))';
for ip = 1:numel(P)
    pr = P(ip);
    Mp = M(ismember(cell2mat(M(:, 5)), pr.tiers), :);
    nAll = max(N, NMv);
    X = simulate_eeg(pr.type, rates, 30, 'N', nAll, 'Seed', pr.seed, pr.args{:});
    XN = simulate_eeg(pr.type, [512 1024], 30, 'N', nAll, 'Seed', pr.seed, pr.args{:});
    for ir = 1:numel(rates)
        fs = rates(ir);
        for conv = plan{ir, 2}
            job = struct('part', 'rate', 'proc', pr.name, 'procArgs', {pr.args}, 'seed', pr.seed, ...
                'N', N, 'fs', fs, 'dur', 30, 'conv', conv{1}, 'rows', (1:N)', 'K', 1, 'isRef', false);
            switch conv{1}
                case {'samples', 'time'}, Y = X{ir};
                case 'resample',          Y = resample(X{ir}.', 256, fs).';
                case 'fixedN'                    % 7680 samples: 15 s at 512 Hz, 7.5 s at 1024 Hz
                    job.dur = 7680 / fs;
                    Y = XN{fs == [512 1024]}(:, 1:7680);
            end
            run_split(o, Mp, job, Y, N, NMv);
        end
    end
end
end


function run_length(o, M, N, NRef, NMv)
P = processes(); P = P(ismember({P.name}, {'white', 'alpha_bp', 'rossler_bp', 'exp2_bp'}));
durs = [2 5 10 20 30 60];
multi = cell2mat(M(:, 4));
% arm: rate, setting, reference length, longest segment (univariate, multivariate)
arms = struct('fs', {256, 512}, 'conv', {'samples', 'time'}, 'ref', {180, 60}, ...
    'maxUni', {60, 30}, 'maxMv', {30, 0});
for ia = 1:numel(arms)
    a = arms(ia);
    for ip = 1:numel(P)
        pr = P(ip);
        for grp = 1:2
            Mg = M(multi == (grp == 2) & ismember(cell2mat(M(:, 5)), pr.tiers), :);
            dmax = a.maxUni; ref = a.ref; nRef = NRef; nSig = N;
            if grp == 2, dmax = a.maxMv; ref = 2 * a.maxMv; nRef = 4 * NRef; nSig = NMv; end   % 4 signals per dataset
            if isempty(Mg) || dmax == 0, continue, end
            % reference: the process value, from separate signals
            R = simulate_eeg(pr.type, a.fs, ref, 'N', nRef, 'Seed', pr.seed + 1000, pr.args{:});
            job = struct('part', 'length', 'proc', pr.name, 'procArgs', {pr.args}, 'seed', pr.seed + 1000, ...
                'N', nRef, 'fs', a.fs, 'dur', ref, 'conv', a.conv, 'rows', (1:nRef)', 'K', 1, 'isRef', true);
            run_job(o, Mg, job, R);
            X = simulate_eeg(pr.type, a.fs, 4 * dmax, 'N', nSig, 'Seed', pr.seed, pr.args{:});
            for d = durs(durs <= dmax)
                K = min(4, floor(4 * dmax / d));     % non-overlapping segments per signal
                n = round(d * a.fs);
                Y = reshape(permute(reshape(X(:, 1:K*n), nSig, n, K), [3 1 2]), K*nSig, n);   % row (i-1)*K+k: segment k of signal i
                job = struct('part', 'length', 'proc', pr.name, 'procArgs', {pr.args}, 'seed', pr.seed, ...
                    'N', nSig, 'fs', a.fs, 'dur', d, 'conv', a.conv, 'rows', repelem((1:nSig)', K), 'K', K, 'isRef', false);
                run_job(o, Mg, job, Y);
            end
        end
    end
end
end


function run_real(o, M)
assert(~isempty(o.RealData) && exist(o.RealData, 'dir') == 7, 'give ''RealData'', a folder of .set files');
F = dir(fullfile(o.RealData, '*.set'));
nS = numel(F);
fprintf('%d recordings in %s\n', nS, o.RealData);
D = cell(nS, 1); fs = zeros(nS, 1);
for k = 1:nS
    EEG = pop_loadset('filename', F(k).name, 'filepath', F(k).folder, 'verbose', 'off');
    [ok, ci] = ismember(lower(o.Channels), lower({EEG.chanlocs.labels}));
    assert(all(ok), 'channels missing in %s', F(k).name);
    D{k} = double(EEG.data(ci, :)); fs(k) = EEG.srate;
end
assert(all(fs == fs(1)), 'recordings at different rates');
fs = fs(1); nC = numel(o.Channels);
short = cellfun(@(x) size(x, 2), D) < 60 * fs;
if any(short)
    warning('left out (shorter than 60 s): %s', strjoin({F(short).name}, ', '));
    D = D(~short); F = F(~short); nS = numel(D);
end
% yardstick: the first 60 s
X = cell2mat(cellfun(@(x) x(:, 1:60*fs), D, 'UniformOutput', false));   % rows: channel c of subject s at (s-1)*nC+c
job = struct('part', 'real', 'proc', 'yardstick', 'procArgs', {{F.name}}, 'seed', 0, 'N', nS, ...
    'fs', fs, 'dur', 60, 'conv', 'samples', 'rows', repelem((1:nS)', nC), 'K', nC, 'isRef', true);
run_job(o, M, job, X);
% split-half: segment A from 0 s, segment B from 30 s, each d long
for d = [2 5 10 20 30]
    n = round(d * fs);
    for half = 1:2
        s0 = (half - 1) * 30 * fs;
        X = cell2mat(cellfun(@(x) x(:, s0 + (1:n)), D, 'UniformOutput', false));
        job = struct('part', 'real', 'proc', sprintf('half%d', half), 'procArgs', {{F.name}}, 'seed', 0, ...
            'N', nS, 'fs', fs, 'dur', d, 'conv', 'samples', 'rows', repelem((1:nS)', nC), 'K', nC, 'isRef', false);
        run_job(o, M, job, X);
    end
end
end


function run_pilot(o, M)
% four signals (one dataset for the multivariate measures) in the heaviest
% conditions; the cost of 300 s is about 25 times that of 60 s (N^2)
pr = processes(); pr = pr(1);
X = simulate_eeg(pr.type, [256 1024], 60, 'N', 4, 'Seed', 1, pr.args{:});
for c = {{1024, 30, 'samples'}, {1024, 30, 'time'}, {256, 60, 'samples'}, {256, 30, 'samples'}}
    [fs, d, conv] = c{1}{:};
    x = X{fs == [256 1024]}(:, 1:d*fs);
    job = struct('part', 'pilot', 'proc', pr.name, 'procArgs', {pr.args}, 'seed', 1, 'N', 4, ...
        'fs', fs, 'dur', d, 'conv', conv, 'rows', (1:4)', 'K', 1, 'isRef', false);
    run_job(o, M, job, x);
end
end


%% ------------------------------------------------------------------ running
function run_job(o, M, job, X)
% Every measure on the rows of X; one file per measure
for k = 1:size(M, 1)
    [label, measure, extra, multi] = M{k, 1:4};
    args = [{'measure', measure}, extra];
    if strcmp(job.conv, 'time'), args = [args, {'timebase', 256}]; end %#ok<AGROW>
    fsRun = job.fs; if strcmp(job.conv, 'resample'), fsRun = 256; end
    f = fullfile(o.OutDir, sprintf('%s__%s.mat', job_name(job), label));
    sig = struct('job', rmfield(job, 'rows'), 'args', {args}, 'size', size(X), ...
        'dataHash', data_hash(X), 'code', o.code);
    if exist(f, 'file')
        try
            old = load(f, 'sig', 'err');
            if isequal(old.sig, sig) && (isempty(old.err) || ~o.RetryFailed), continue, end
        catch      % unreadable (e.g. a run stopped while saving): compute again
        end
    end
    t = tic; err = ''; warn = {}; v = struct(); scales = [];
    try
        if multi
            [v, scales, warn] = run_multivariate(X, fsRun, args, job);
        else
            [v, scales, warn] = run_ascent(X, fsRun, args, true);
        end
    catch ME
        err = ME.message;
        warning('%s: %s', f, err);
    end
    seconds = toc(t); rows = job.rows;
    if multi, rows = mv_rows(job); end
    tmp = [f '.part.mat'];
    save(tmp, 'v', 'scales', 'err', 'warn', 'sig', 'seconds', 'rows', 'job');
    movefile(tmp, f, 'f');
    fprintf('[%s] %s %s: %.0f s%s\n', char(datetime('now', 'Format', 'HH:mm:ss')), job_name(job), label, ...
        seconds, ifelse(isempty(err), '', ' FAILED'));
end
end


function n = job_name(job)
n = sprintf('%s_%s_%dHz_%s_%gs', job.part, job.proc, job.fs, job.conv, job.dur);
end


function [v, scales, warn] = run_ascent(X, fs, args, parallel)
% ascent_compute on the rows of X as channels of one dataset
EEG = eeg_emptyset();
EEG.data = X; EEG.srate = fs; [EEG.nbchan, EEG.pnts] = size(X); EEG.trials = 1; EEG.ref = 'average';
EEG.xmin = 0; EEG.xmax = (EEG.pnts - 1) / fs; EEG.times = (0:EEG.pnts-1) / fs * 1000;
EEG.chanlocs = struct('labels', arrayfun(@(k) sprintf('S%d', k), 1:EEG.nbchan, 'UniformOutput', false));
E = []; %#ok<NASGU>
txt = evalc(['E = ascent_compute(EEG, args{:}, ''vis'', false, ''parallel'', parallel, ''progress'', false, ' ...
    '''save'', ''never'', ''spectralcovariates'', false);']);
warn = unique(regexp(txt, 'Warning: [^\n]*', 'match'))';
out = E.ascent.(args{2});
v = struct();
if isstruct(out.data)
    for fn = fieldnames(out.data)'
        x = out.data.(fn{1});
        if isnumeric(x) && size(x, 1) == size(X, 1) && size(x, 2) == 1, v.(fn{1}) = double(x); end
    end
else
    v.value = double(out.data);
end
scales = [];   % scale factors, in samples at fs
if isfield(out, 'timescales'), scales = round(out.timescales * fs); end
end


function [v, scales, warn] = run_multivariate(X, fs, args, job)
% Datasets of 4 signals (signals 4j-3..4j, segment k). Synthetic signals are
% mixed: in the rate part by a random matrix per dataset (seeded, so the same at
% every rate), in the length part by one fixed matrix (the error then holds no
% spread across matrices); real EEG is left as recorded.
idx = mv_index(job);
nd = size(idx, 1);
Xs = cell(nd, 1);
for d = 1:nd
    switch job.part
        case 'real',   A = eye(4);
        case 'length', A = mixing(7000);
        otherwise,     A = mixing(7000 + d);
    end
    Xs{d} = A * X(idx(d, :), :);
end
vals = cell(nd, 1); sc = cell(nd, 1); wn = cell(nd, 1);
parfor d = 1:nd
    [vd, sc{d}, wn{d}] = run_ascent(Xs{d}, fs, args, false);
    vals{d} = vd.value;
end
v = struct('value', vertcat(vals{:}));
scales = sc{1}; warn = unique(vertcat(wn{:}));
end


function A = mixing(seed)
rs = RandStream('mt19937ar', 'Seed', seed);
A = eye(4) + .4 * randn(rs, 4); A = A ./ sqrt(sum(A.^2, 2));
end


function run_split(o, M, job, Y, N, NMv)
% univariate measures on the first N signals, multivariate on the first NMv
multi = cell2mat(M(:, 4));
if any(~multi)
    run_job(o, M(~multi, :), setfield(setfield(job, 'N', N), 'rows', (1:N)'), Y(1:N, :)); %#ok<SFLD>
end
if any(multi)
    run_job(o, M(multi, :), setfield(setfield(job, 'N', NMv), 'rows', (1:NMv)'), Y(1:NMv, :)); %#ok<SFLD>
end
end


function idx = mv_index(job)
% rows of X forming each 4-signal dataset
if strcmp(job.part, 'real')       % the first 4 channels of each subject
    idx = (0:job.N-1)' * job.K + (1:4);
else                              % signals 4j-3..4j, same segment k
    nG = floor(job.N / 4); idx = zeros(nG * job.K, 4); r = 0;
    for g = 1:nG
        for k = 1:job.K
            r = r + 1; idx(r, :) = ((4*g-4:4*g-1)) * job.K + k;
        end
    end
end
end


function rows = mv_rows(job)
% the unit (signal group or subject) of each multivariate value
if strcmp(job.part, 'real'), rows = (1:job.N)';
else, rows = repelem((1:floor(job.N / 4))', job.K);
end
end


function h = data_hash(X)
md = java.security.MessageDigest.getInstance('MD5');
md.update(typecast(double(X(:)), 'uint8'));
h = sprintf('%02x', typecast(md.digest(), 'uint8'));
end


function h = code_checksum(root)
% MD5 of the code that produces the values: the toolbox code, and this file up
% to its summary section
F = [dir(fullfile(root, 'functions', '*.m')); dir(fullfile(root, 'ascent_compute.m')); ...
     dir(fullfile(root, 'ascent_get_params.m'))];
md = java.security.MessageDigest.getInstance('MD5');
for f = F'
    md.update(uint8(fileread(fullfile(f.folder, f.name))));
end
me = fileread([mfilename('fullpath') '.m']);
md.update(uint8(me(1:regexp(me, '^%% -+ summary', 'once', 'lineanchors') - 1)));
h = sprintf('%02x', typecast(md.digest(), 'uint8'));
end


function y = ifelse(c, a, b)
if c, y = a; else, y = b; end
end


%% ------------------------------------------------------------------ summary
function summarize(outDir, code)
% code: checksum the files must carry ('' accepts any)
F = dir(fullfile(outDir, '*__*.mat'));
F = F(~endsWith({F.name}, '.part.mat'));
if isempty(F), error('no result files in %s', outDir); end
need = {'v', 'scales', 'err', 'rows', 'job', 'sig'};
R = cell(numel(F), 1); keep = false(numel(F), 1);
for k = 1:numel(F)
    try
        s = load(fullfile(F(k).folder, F(k).name), need{:});
        keep(k) = all(isfield(s, need)) && (isempty(code) || (isfield(s.sig, 'code') && strcmp(s.sig.code, code)));
        if keep(k), R{k} = rmfield(s, setdiff(fieldnames(s), need)); end
    catch
    end
end
fprintf('%d of %d result files used (current code, readable)\n', nnz(keep), numel(F));
if ~any(keep), error('no usable result files in %s (current code, readable)', outDir); end
F = F(keep); R = vertcat(R{keep});
lab = arrayfun(@(f) extractAfter(extractBefore(f.name, '.mat'), '__'), F, 'UniformOutput', false);
R = prep_fields(R, lab);
part = arrayfun(@(r) r.job.part, R, 'UniformOutput', false);
Y = yardstick(R, lab, part);
rows = {};
rows = [rows; rate_rows(R, lab, part, Y)];
rows = [rows; length_rows(R, lab, part, Y)];
rows = [rows; real_rows(R, lab, part)];
T = cell2table(rows, 'VariableNames', {'part', 'signal', 'measure', 'field', 'scale_ref', ...
    'fs', 'params', 'dur', 'n_units', 'pct_undefined', 'failed', 'mean', 'bias', 'bias_lo', 'bias_hi', ...
    'rmse', 'rmse_hi', 'yard_sd', 'bias_sd', 'bias_lo_sd', 'bias_hi_sd', 'rmse_hi_sd', 'icc', 'icc_lo', ...
    'icc_hi', 'pass'});
writetable(T, fullfile(outDir, 'summary.csv'));
writetable(min_length_table(T), fullfile(outDir, 'min_length.csv'));
fprintf('%d rows written to %s\n', height(T), fullfile(outDir, 'summary.csv'));
end


function R = prep_fields(R, lab)
% Aperiodic: alpha power compared in dB (synthetic signals have unit variance, EEG
% is in uV^2/Hz); alpha_osc (raw minus fit, can be negative) left out
for i = find(strcmp(lab, 'Aperiodic'))'
    v = R(i).v;
    if isfield(v, 'alpha_raw'), x = v.alpha_raw; x(x <= 0) = NaN; v.alpha_raw = 10 * log10(x); end
    if isfield(v, 'alpha_osc'), v = rmfield(v, 'alpha_osc'); end
    R(i).v = v;
end
end


function Y = yardstick(R, lab, part)
% between-subject SD per measure, field and scale (256-Hz scale factor), averaged
% over channels; from the 'real' yardstick files
Y = struct();
for i = find(strcmp(part, 'real'))'
    if ~strcmp(R(i).job.proc, 'yardstick') || ~isempty(R(i).err), continue, end
    for fn = fieldnames(R(i).v)'
        x = R(i).v.(fn{1});
        u = R(i).rows;                              % subject of each row
        nC = R(i).job.K;
        sdc = zeros(1, size(x, 2));
        if size(x, 1) == R(i).job.N * nC            % channels x subjects
            for c = 1:nC
                sdc = sdc + std(x(c:nC:end, :), 0, 1, 'omitnan') / nC;
            end
        else                                        % one value per subject
            sdc = std(x, 0, 1, 'omitnan');
        end
        Y.(lab{i}).(fn{1}) = struct('sd', sdc, 'scales', R(i).scales);
    end
end
end


function sd = yard_sd(Y, label, field, refScale)
sd = NaN;
if ~isfield(Y, label) || ~isfield(Y.(label), field), return, end
y = Y.(label).(field);
if isempty(y.scales), sd = y.sd(1); return, end
j = find(y.scales == refScale, 1);
if ~isempty(j), sd = y.sd(j); end
end


function rows = rate_rows(R, lab, part, Y)
% paired change from the same signals at 256 Hz ('samples', 30 s); 90% CI
rows = {};
isRate = strcmp(part, 'rate');
for i = find(isRate)'
    r = R(i);
    j = find(isRate & strcmp(lab, lab{i}) & arrayfun(@(x) strcmp(x.job.proc, r.job.proc) && ...
        x.job.fs == 256 && strcmp(x.job.conv, 'samples'), R), 1);
    if isempty(j), continue, end
    assert(R(j).job.N == r.job.N && R(j).job.seed == r.job.seed, 'unpaired files: %s', lab{i});
    C = aligned_columns(r, R(j));
    for k = 1:size(C, 1)
        [fn, ci, cj, sref, failed] = C{k, :};
        n = 0; m = NaN; b = NaN(1, 3); und = 100;
        if ~failed
            x = r.v.(fn)(:, ci); d = x - R(j).v.(fn)(:, cj);
            und = 100 * mean(~isfinite(x)); m = mean(x, 'omitnan');
            [b, n] = mean_ci(d, .90);
        end
        sd = yard_sd(Y, lab{i}, fn, sref);
        pass = ~failed && und == 0 && b(2) / sd >= -.1 && b(3) / sd <= .1;
        rows(end+1, :) = {'rate', r.job.proc, lab{i}, fn, sref, r.job.fs, r.job.conv, r.job.dur, n, und, failed, ...
            m, b(1), b(2), b(3), NaN, NaN, sd, b(1)/sd, b(2)/sd, b(3)/sd, NaN, NaN, NaN, NaN, pass}; %#ok<AGROW>
    end
end
end


function rows = length_rows(R, lab, part, Y)
% segments against the process value (mean of the reference signals);
% bias: mean over signals of each signal's mean error, 95% CI; RMSE over all
% segments, 95% upper bound by bootstrap over signals
rows = {};
isLen = strcmp(part, 'length');
for i = find(isLen & ~arrayfun(@(x) x.job.isRef, R))'
    r = R(i);
    j = find(isLen & strcmp(lab, lab{i}) & arrayfun(@(x) x.job.isRef && strcmp(x.job.proc, r.job.proc) && ...
        x.job.fs == r.job.fs && strcmp(x.job.conv, r.job.conv), R), 1);
    if isempty(j), continue, end
    assert(R(j).job.seed == r.job.seed + 1000, 'reference of %s is not from this design', lab{i});
    C = aligned_columns(r, R(j));
    for k = 1:size(C, 1)
        [fn, ci, cj, sref, failed] = C{k, :};
        n = 0; m = NaN; b = NaN(1, 3); und = 100; rm = NaN; rmHi = NaN;
        if ~failed
            x = r.v.(fn)(:, ci); rv = R(j).v.(fn)(:, cj); mu = mean(rv, 'omitnan');
            und = 100 * mean(~isfinite(x)); m = mean(x, 'omitnan');
            [g, ~, u] = unique(r.rows);
            xu = accumarray(u, x, [numel(g) 1], @(z) mean(z, 'omitnan'));
            [b, n] = welch_ci(xu, rv, .95);
            [rm, rmHi] = rmse_bound(x, u, numel(g), rv);
        end
        sd = yard_sd(Y, lab{i}, fn, sref);
        bmax = max(abs(b(2:3)));
        pass = ~failed && und == 0 && bmax / sd < .1 && rmHi / sd < .5;
        rows(end+1, :) = {'length', r.job.proc, lab{i}, fn, sref, r.job.fs, r.job.conv, r.job.dur, n, und, failed, ...
            m, b(1), b(2), b(3), rm, rmHi, sd, b(1)/sd, b(2)/sd, b(3)/sd, rmHi/sd, NaN, NaN, NaN, pass}; %#ok<AGROW>
    end
end
end


function rows = real_rows(R, lab, part)
% yardstick values, and the split-half ICC(A,1) of the two halves, averaged
% over channels, with a 95% bootstrap CI over subjects
rows = {};
isReal = strcmp(part, 'real');
for i = find(isReal & arrayfun(@(x) strcmp(x.job.proc, 'yardstick'), R))'
    r = R(i);
    if ~isempty(r.err), continue, end
    for fn = fieldnames(r.v)'
        sc = r.scales; if isempty(sc), sc = 0; end
        for c = 1:size(r.v.(fn{1}), 2)
            x = r.v.(fn{1})(:, c);
            rows(end+1, :) = {'real', 'yardstick', lab{i}, fn{1}, sc(min(c, end)), r.job.fs, r.job.conv, r.job.dur, ...
                numel(unique(r.rows)), 100 * mean(~isfinite(x)), false, mean(x, 'omitnan'), NaN, NaN, NaN, NaN, NaN, ...
                NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, false}; %#ok<AGROW>
        end
    end
end
for i = find(isReal & arrayfun(@(x) strcmp(x.job.proc, 'half1'), R))'
    r = R(i);
    j = find(isReal & strcmp(lab, lab{i}) & arrayfun(@(x) strcmp(x.job.proc, 'half2') && x.job.dur == r.job.dur, R), 1);
    if isempty(j), continue, end
    C = aligned_columns(r, R(j));
    for k = 1:size(C, 1)
        [fn, ci, cj, sref, failed] = C{k, :};
        icc = NaN(1, 3); und = 100;
        if ~failed
            a = r.v.(fn)(:, ci); b = R(j).v.(fn)(:, cj);
            und = 100 * mean(~isfinite([a; b]));
            icc = icc_channels(a, b, r.rows);
        end
        rows(end+1, :) = {'real', 'split-half', lab{i}, fn, sref, r.job.fs, r.job.conv, r.job.dur, ...
            numel(unique(r.rows)), und, failed, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
            icc(1), icc(2), icc(3), ~failed && und == 0 && icc(2) >= .75}; %#ok<AGROW>
    end
end
end


function C = aligned_columns(r, q)
% {field, column in r, column in q, 256-Hz scale factor, failed}: one row per
% scale of the reference q and per field of either file. A scale of q is found
% in r by scale factor ('samples', 'fixedN'), or as ascent_compute rounds it at
% r's rate ('time', 'resample'): two reference scales may then share a column.
fr = cell(1, 0); fq = cell(1, 0);
if isempty(r.err), fr = fieldnames(r.v)'; end
if isempty(q.err), fq = fieldnames(q.v)'; end
C = cell(0, 5);
[kr, kq, sref] = scale_keys(r, q);
fns = reshape(union(fr, fq), 1, []);      % union can return a column, and for loops over columns
if isempty(fns), fns = {'(failed)'}; end  % failed on both sides: still one undefined row per scale
for fn = fns
    if ~ismember(fn{1}, fr) || ~ismember(fn{1}, fq)
        % failed or missing on one side: one undefined row per scale of the reference
        for k = 1:numel(kq), C(end+1, :) = {fn{1}, NaN, NaN, sref(k), true}; end %#ok<AGROW>
        continue
    end
    [tf, loc] = ismember(kq, kr);
    for k = 1:numel(kq)
        if tf(k), C(end+1, :) = {fn{1}, loc(k), k, sref(k), false};     %#ok<AGROW>
        else,     C(end+1, :) = {fn{1}, NaN, NaN, sref(k), true};       %#ok<AGROW>  dropped in r (short data)
        end
    end
end
end


function [kr, kq, sref] = scale_keys(r, q)
% kr: r's scale factors; kq: q's scales as r's scale factors; sref: q's scales
% as 256-Hz scale factors (for the yardstick)
sq = q.scales; sr = r.scales;
if isempty(sq), sq = 0; end
if isempty(sr), sr = 0; end
sq = sq(:)'; sr = sr(:)';
kr = sr; kq = sq;
fsr = r.job.fs; if strcmp(r.job.conv, 'resample'), fsr = 256; end
fsq = q.job.fs; if strcmp(q.job.conv, 'resample'), fsq = 256; end
if any(strcmp(r.job.conv, {'time', 'resample'})) && any(sq > 0)
    kq = round(sq * fsr / fsq);
end
sref = sq;
if strcmp(q.job.conv, 'time') && any(sq > 0), sref = round(sq * 256 / fsq); end
end


function [b, n] = mean_ci(x, level)
% mean and its t confidence interval: [mean lo hi]
x = x(isfinite(x)); n = numel(x);
if n < 2, b = [mean(x) NaN NaN]; return, end
h = tinv(1 - (1 - level)/2, n - 1) * std(x) / sqrt(n);
b = [mean(x), mean(x) - h, mean(x) + h];
end


function [b, n] = welch_ci(xu, rv, level)
% mean of xu minus mean of rv, with a Welch CI (both means estimated): [d lo hi]
xu = xu(isfinite(xu)); rv = rv(isfinite(rv)); n = numel(xu); nr = numel(rv);
d = mean(xu) - mean(rv);
if n < 2 || nr < 2, b = [d NaN NaN]; return, end
a = var(xu) / n; c = var(rv) / nr; se = sqrt(a + c);
df = (a + c)^2 / (a^2 / (n - 1) + c^2 / (nr - 1));
if se == 0, h = 0; else, h = tinv(1 - (1 - level)/2, df) * se; end
b = [d, d - h, d + h];
end


function [rm, hi] = rmse_bound(x, u, nU, rv)
% RMSE of the values x against the reference mean, and its 95% upper bound by a
% bootstrap that draws both the units (with their segments) and the reference
% signals
rv = rv(isfinite(rv)); nr = numel(rv);
ok = isfinite(x);
rm = sqrt(mean((x(ok) - mean(rv)).^2));
% per unit: sum of x, sum of x^2 and count, so that sum((x - mu)^2) is cheap for any mu
s1 = accumarray(u(ok), x(ok), [nU 1]); s2 = accumarray(u(ok), x(ok).^2, [nU 1]); cnt = accumarray(u(ok), 1, [nU 1]);
rs = RandStream('mt19937ar', 'Seed', 1); B = 2000;
pick = randi(rs, nU, nU, B);                       % units drawn, [nU x B]
mu = mean(rv(randi(rs, nr, nr, B)), 1);            % reference means, [1 x B]
S1 = sum(s1(pick), 1); S2 = sum(s2(pick), 1); C = sum(cnt(pick), 1);
hi = prctile(sqrt(max(S2 - 2 * mu .* S1 + C .* mu.^2, 0) ./ C), 95);
end


function icc = icc_channels(a, b, subj)
% ICC(A,1) of two measurements per subject, per channel, averaged over channels;
% 95% bootstrap CI over subjects. Rows: channel c of subject s.
[g, ~, u] = unique(subj); nS = numel(g); nC = numel(a) / nS;
assert(isequal(u(:)', repelem(1:nS, nC)), 'rows must be channels within subjects');
A = reshape(a, nC, nS)'; Bm = reshape(b, nC, nS)';   % [subjects x channels]
f = @(ix) mean(arrayfun(@(c) icc_a1([A(ix, c) Bm(ix, c)]), 1:nC), 'omitnan');
rs = RandStream('mt19937ar', 'Seed', 1); bs = zeros(2000, 1);
for k = 1:2000, bs(k) = f(randi(rs, nS, nS, 1)); end
icc = [f(1:nS), prctile(bs, [2.5 97.5])];
end


function v = icc_a1(Z)
% ICC(A,1), McGraw & Wong (1996): two-way, absolute agreement, single measure
Z = Z(all(isfinite(Z), 2), :); [n, k] = size(Z);
if n < 3, v = NaN; return, end
gm = mean(Z(:));
msr = k * sum((mean(Z, 2) - gm).^2) / (n - 1);
msc = n * sum((mean(Z, 1) - gm).^2) / (k - 1);
sse = sum((Z - mean(Z, 2) - mean(Z, 1) + gm).^2, 'all');
mse = sse / ((n - 1) * (k - 1));
v = (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n);
end


function T = min_length_table(S)
% Shortest length from which every longer length passes (NaN: none passes)
L = S(S.part == "length" | (S.part == "real" & S.signal == "split-half"), :);
if isempty(L), T = table(); return, end
[G, keys] = findgroups(L(:, {'part', 'signal', 'measure', 'field', 'scale_ref', 'fs', 'params'}));
minDur = splitapply(@first_passing, L.dur, L.pass, G);
maxDur = splitapply(@max, L.dur, G);
T = [keys, table(minDur, maxDur)];
end


function d = first_passing(dur, pass)
[dur, o] = sort(dur); pass = pass(o);
k = find(~pass, 1, 'last');
if isempty(k), d = dur(1); elseif k == numel(dur), d = NaN; else, d = dur(k + 1); end
end
