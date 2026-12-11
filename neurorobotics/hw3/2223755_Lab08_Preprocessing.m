clear; close all; clc;

%% Configuration

CAL_FILES = { ...
    'ah7.20170613.161402.offline.mi.mi_bhbf.gdf', ...
    'ah7.20170613.162331.offline.mi.mi_bhbf.gdf', ...
    'ah7.20170613.162934.offline.mi.mi_bhbf.gdf'};
EVA_FILES = { ...
    'ah7.20170613.170929.online.mi.mi_bhbf.ema.gdf', ...
    'ah7.20170613.171649.online.mi.mi_bhbf.dynamic.gdf', ...
    'ah7.20170613.172356.online.mi.mi_bhbf.dynamic.gdf', ...
    'ah7.20170613.173100.online.mi.mi_bhbf.ema.gdf'};
OUT_FILES = {'calibration_features.mat', 'evaluation_features.mat'};
BIOSIG_DIR = '../toolboxes/biosig/biosig';

wlength = 0.5;   % s
wshift = 0.0625; % s
pshift = 0.25;   % s
mlength = 1;     % s
winconv = 'backward';
FREQS = 4:2:48;  % Hz
cues = [773 771];
chLabels = {'Fz', 'FC3', 'FC1', 'FCz', 'FC2', 'FC4', ...
            'C3', 'C1', 'Cz', 'C2', 'C4', ...
            'CP3', 'CP1', 'CPz', 'CP2', 'CP4'};

if isempty(which('sload'))
    p = strsplit(genpath(BIOSIG_DIR), pathsep);
    addpath(strjoin(p(~cellfun(@isempty, p) & ~contains(p, 'maybe-missing')), pathsep));
end

%% 1.1

assert(isempty(intersect(CAL_FILES, EVA_FILES)), 'Calibration and evaluation files overlap');
sets = {CAL_FILES, EVA_FILES};
setNames = {'calibration', 'evaluation'};

L = load('laplacian16.mat');
lap = L.lap;
assert(isequal(size(lap), [16 16]));

for k = 1:2
    files = sets{k};
    fprintf('--- %s (%d runs)\n', setNames{k}, numel(files));

    X = [];
    Ck = [];
    Tk = [];
    Rk = [];
    Pk = [];
    Wk = [];
    TRIALS = zeros(0, 5);
    nBad = 0;

    for i = 1:numel(files)
        [s, h] = sload(files{i});
        samplerate = h.SampleRate;
        assert(samplerate == 512 && size(s, 2) == 17);
        s = s(:, 1:end-1);
        s_lap = s * lap;

        [PSD, f] = proc_spectrogram(s_lap, wlength, wshift, pshift, samplerate, mlength);
        fIdx = FREQS / 2 + 1;
        assert(isequal(f(fIdx)', FREQS));
        PSD = PSD(:, fIdx, :);
        f = f(fIdx);
        nWin = size(PSD, 1);

        EV = h.EVENT;
        % proc_pos2win as in Lab06. It ignores the 8 rows dropped by the 1 s moving average,
        % so each event lands in a window ending ~0.5 s after it (kept as in the handout).
        POSwin = proc_pos2win(EV.POS, wshift*samplerate, winconv, wlength*samplerate);
        ENDwin = proc_pos2win(EV.POS + EV.DUR - 1, wshift*samplerate, winconv, wlength*samplerate);
        assert(all(POSwin >= 1) && all(ENDwin <= nWin) && all(ENDwin >= POSwin));

        % 1.3 labels of every window of the run
        c = zeros(nWin, 1); % class
        t = zeros(nWin, 1); % trial
        ph = zeros(nWin, 1); % 1 = cue, 2 = continuous feedback
        trial = 0;
        for e = 1:numel(EV.TYP)
            if ismember(EV.TYP(e), [771 773 783])
                trial = trial + 1;
                assert(EV.TYP(e+1) == 781, 'Run %d: cue not followed by feedback', i);
                if ismember(EV.TYP(e), cues)
                    a = POSwin(e);
                    b = ENDwin(e+1);
                    assert(all(c(a:b) == 0));
                    c(a:b) = EV.TYP(e);
                    t(a:b) = trial;
                    ph(a:b) = 1;
                    ph(POSwin(e+1):b) = 2;
                    TRIALS(end+1, :) = [i trial EV.TYP(e) POSwin(e+1) b];
                end
            end
        end

        % drop the windows shared with the fixation
        for e = find(EV.TYP == 786)'
            c(POSwin(e):ENDwin(e)) = 0;
        end
        sel = c ~= 0;

        P = PSD(sel, :, :);
        bad = squeeze(any(any(~isfinite(P) | P <= 0, 2), 3));
        nBad = nBad + nnz(bad);
        idx = find(sel);
        idx = idx(~bad);

        logP = log(PSD(idx, :, :));
        X = [X; reshape(logP, numel(idx), [])];
        Ck = [Ck; c(idx)];
        Tk = [Tk; t(idx)];
        Rk = [Rk; i * ones(numel(idx), 1)];
        Pk = [Pk; ph(idx)];
        Wk = [Wk; idx];

        fprintf('Run %d: %s, %d windows, %d hands + %d feet trials, %d windows kept\n', i, files{i}, nWin, ...
            nnz(TRIALS(:, 1) == i & TRIALS(:, 3) == 773), nnz(TRIALS(:, 1) == i & TRIALS(:, 3) == 771), numel(idx));
    end

    % 1.2
    fprintf('Invalid windows removed: %d\n', nBad);
    assert(all(isfinite(X(:))));

    [fIdxGrid, chIdxGrid] = ndgrid(1:numel(f), 1:numel(chLabels));
    lookup = table((1:numel(f) * numel(chLabels))', f(fIdxGrid(:)), chLabels(chIdxGrid(:))', ...
        'VariableNames', {'Column', 'Frequency', 'Channel'});
    TRIALS = array2table(TRIALS, 'VariableNames', {'Run', 'Trial', 'Class', 'FbStart', 'FbEnd'});

    settings = struct('files', {files}, 'wlength', wlength, 'wshift', wshift, 'pshift', pshift, ...
        'mlength', mlength, 'winconv', winconv, 'samplerate', samplerate, 'f', f, 'chLabels', {chLabels}, ...
        'log', 'natural', 'interval', 'cue onset -> end of 781, fixation windows removed', ...
        'invalid', 'windows with non-finite or non-positive PSD removed');

    save(OUT_FILES{k}, 'X', 'Ck', 'Tk', 'Rk', 'Pk', 'Wk', 'TRIALS', 'lookup', 'settings');
    fprintf('Saved %s: X %d x %d, %d trials\n', OUT_FILES{k}, size(X, 1), size(X, 2), height(TRIALS));
end
