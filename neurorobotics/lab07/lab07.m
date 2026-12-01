clear; close all; clc;
%%
% Local functions

function lbl = labelEvents(EVENT, sizes)
n = sum(sizes);
Tk = zeros(n, 1);
Fk = zeros(n, 1);
Ak = zeros(n, 1);
CFk = zeros(n, 1);
Rk = zeros(n, 1);

last = 1;
ends = cumsum(sizes);
for i = 1:numel(sizes)
    Rk(last:ends(i)) = i;
    last = ends(i) + 1;
end

trial = 0;
startTrial = NaN;
for i = 1:numel(EVENT.POS)
    a = EVENT.POS(i);
    b = a + EVENT.DUR(i) - 1;
    if i > 1 && Rk(EVENT.POS(i-1)) ~= Rk(a)
        trial = 0;
    end
    switch EVENT.TYP(i)
        case 1
            trial = trial + 1;
            startTrial = a;
        case 786
            Fk(a:b) = 786;
        case {771, 773}
            Ak(a:b) = EVENT.TYP(i);
        case 781
            CFk(a:b) = 781;
            Tk(startTrial:b) = trial;
        otherwise
            error('Unknown event type %d', EVENT.TYP(i));
    end
end
lbl = struct('Tk', Tk, 'Fk', Fk, 'Ak', Ak, 'CFk', CFk, 'Rk', Rk);
end

function [F, mu, sd2, n, valid] = fisherScore(X, Ck, cues, minDen)
nFeat = size(X, 2);
mu = zeros(2, nFeat);
sd2 = zeros(2, nFeat);
n = zeros(2, 1);
for k = 1:2
    Xk = X(Ck == cues(k), :);
    n(k) = size(Xk, 1);
    mu(k, :) = mean(Xk, 1);
    sd2(k, :) = var(Xk, 0, 1);
end
num = (mu(1, :) - mu(2, :)).^2;
den = sd2(1, :) + sd2(2, :);
valid = all(n >= 2) & isfinite(num) & isfinite(den) & den > minDen;
F = NaN(1, nFeat);
F(valid) = num(valid) ./ den(valid);
end
%%
% Configuration

MAT_FILES = { ...
    'ah7.20170613.161402.offline.mi.mi_bhbf.mat', ...
    'ah7.20170613.162331.offline.mi.mi_bhbf.mat', ...
    'ah7.20170613.162934.offline.mi.mi_bhbf.mat'};
OUT_PDF = 'Lab07.pdf';
OUT_MAT = 'Lab07_features.mat';

cues = [773 771];
cueNames = {'both hands', 'both feet'};
N_SELECT = 2;
MIN_DEN = 1e-10; % below this the Fisher denominator is considered zero
CHECK_PAIR = {'C3', 12}; % known channel-frequency pair for the mapping check
%%
% 1.1

N_RUNS = numel(MAT_FILES);
runs = cell(N_RUNS, 1);
for i = 1:N_RUNS
    runs{i} = load(MAT_FILES{i});
end

params = {'f', 'chLabels', 'samplerate', 'wlength', 'wshift', 'pshift', 'mlength', 'winconv'};
for i = 2:N_RUNS
    for k = 1:numel(params)
        assert(isequal(runs{i}.(params{k}), runs{1}.(params{k})), 'Run %d: different %s', i, params{k});
    end
    assert(size(runs{i}.PSD, 2) == size(runs{1}.PSD, 2) && size(runs{i}.PSD, 3) == size(runs{1}.PSD, 3));
end

f = runs{1}.f;
chLabels = runs{1}.chLabels;
wshift = runs{1}.wshift;
fprintf('Spectrogram: wlength %g s, wshift %g s, pshift %g s, mlength %g s, conversion ''%s''\n', ...
    runs{1}.wlength, wshift, runs{1}.pshift, runs{1}.mlength, runs{1}.winconv);
fprintf('Frequencies: %g..%g Hz (%d bins)\n', f(1), f(end), numel(f));
%%
% 1.2 not needed: the Lab06 MAT files are reused.
%%
% 1.3

sizesWin = cellfun(@(x) size(x.PSD, 1), runs);
offsetsWin = [0; cumsum(sizesWin(1:end-1))];

PSD = [];
POS = [];
DUR = [];
TYP = [];
for i = 1:N_RUNS
    PSD = cat(1, PSD, runs{i}.PSD);
    POS = [POS; runs{i}.EVENTwin.POS + offsetsWin(i)];
    DUR = [DUR; runs{i}.EVENTwin.DUR];
    TYP = [TYP; runs{i}.EVENTwin.TYP];
end
EVENTwin = struct('POS', POS, 'DUR', DUR, 'TYP', TYP);

lbl = labelEvents(EVENTwin, sizesWin);
assert(isequal(accumarray(lbl.Rk, 1), sizesWin));
%%
% 2.1

cueIdx = find(EVENTwin.TYP == 773 | EVENTwin.TYP == 771);
fbIdx = find(EVENTwin.TYP == 781);
assert(numel(cueIdx) == numel(fbIdx) && all(fbIdx == cueIdx + 1));

nWinTot = size(PSD, 1);
CkAll = zeros(nWinTot, 1);
TkAll = zeros(nWinTot, 1);
for j = 1:numel(cueIdx)
    a = EVENTwin.POS(cueIdx(j));
    b = EVENTwin.POS(fbIdx(j)) + EVENTwin.DUR(fbIdx(j)) - 1;
    assert(lbl.Rk(a) == lbl.Rk(b) && all(CkAll(a:b) == 0));
    CkAll(a:b) = EVENTwin.TYP(cueIdx(j));
    TkAll(a:b) = lbl.Tk(a);
end

% the first cue window also contains the end of the fixation: drop it
CkAll(lbl.Fk ~= 0) = 0;
TkAll(lbl.Fk ~= 0) = 0;
sel = CkAll ~= 0;
%%
% 2.2

P = PSD(sel, :, :);
Ck = CkAll(sel);
Tk = TkAll(sel);
Rk = lbl.Rk(sel);

assert(all(Tk > 0));
fprintf('Selected windows: %d of %d (cue onset -> end of feedback)\n', numel(Ck), nWinTot);
for i = 1:N_RUNS
    fprintf(' - run %d: %d hands trials (%d windows), %d feet trials (%d windows)\n', i, ...
        numel(unique(Tk(Rk == i & Ck == 773))), nnz(Rk == i & Ck == 773), ...
        numel(unique(Tk(Rk == i & Ck == 771))), nnz(Rk == i & Ck == 771));
end
%%
% 2.3

bad = squeeze(any(any(~isfinite(P) | P <= 0, 2), 3));
fprintf('Windows with non-finite or non-positive PSD: %d (excluded)\n', nnz(bad));
P = P(~bad, :, :);
Ck = Ck(~bad);
Tk = Tk(~bad);
Rk = Rk(~bad);

logP = log(P);
%%
% 2.4

[nWinSel, nFreq, nCh] = size(logP);
X = reshape(logP, nWinSel, nFreq * nCh);

% column j -> frequency index mod(j-1, nFreq)+1, channel index floor((j-1)/nFreq)+1
[fIdxGrid, chIdxGrid] = ndgrid(1:nFreq, 1:nCh);
lookup = table((1:nFreq * nCh)', f(fIdxGrid(:)), chLabels(chIdxGrid(:))', fIdxGrid(:), chIdxGrid(:), ...
    'VariableNames', {'Column', 'Frequency', 'Channel', 'FreqIdx', 'ChIdx'});

chk = find(strcmp(lookup.Channel, CHECK_PAIR{1}) & lookup.Frequency == CHECK_PAIR{2});
assert(isscalar(chk) && isequal(X(:, chk), logP(:, f == CHECK_PAIR{2}, strcmp(chLabels, CHECK_PAIR{1}))));
fprintf('Mapping check: %s %d Hz -> column %d\n', CHECK_PAIR{1}, CHECK_PAIR{2}, chk);

assert(size(X, 1) == numel(Ck) && numel(Ck) == numel(Tk) && numel(Tk) == numel(Rk));
assert(all(isfinite(X(:))));
fprintf('X: %d windows x %d features (%d frequencies x %d channels)\n', size(X, 1), size(X, 2), nFreq, nCh);
%%
% 3

FS = NaN(N_RUNS + 1, nFreq * nCh);
validFS = false(N_RUNS + 1, nFreq * nCh);
for i = 1:N_RUNS
    [FS(i, :), ~, ~, ~, validFS(i, :)] = fisherScore(X(Rk == i, :), Ck(Rk == i), cues, MIN_DEN);
end
[FS(end, :), mu, sd2, nClass, validFS(end, :)] = fisherScore(X, Ck, cues, MIN_DEN);

fprintf('Fisher score: (mu_hands - mu_feet)^2 / (var_hands + var_feet), sample variance, denominator > %g\n', MIN_DEN);
names = [compose('Run %d', 1:N_RUNS), {'Pooled'}];
for i = 1:N_RUNS + 1
    fprintf(' - %s: %d invalid features, max %.3f\n', names{i}, nnz(~validFS(i, :)), max(FS(i, :)));
end
%%
% 4

L = max(FS(:));

fig = figure('Color', 'w', 'Position', [50 50 1600 500]);
for i = 1:N_RUNS + 1
    ax = subplot(1, N_RUNS + 1, i);
    map = reshape(FS(i, :), nFreq, nCh);
    imagesc(ax, 1:nCh, f, map, 'AlphaData', ~isnan(map));
    axis(ax, 'xy');
    set(ax, 'Color', [0.5 0.5 0.5]); % invalid features in gray
    colormap(ax, parula);
    clim(ax, [0 L]);
    cb = colorbar(ax);
    cb.Label.String = 'Fisher score';
    xticks(ax, 1:nCh);
    xticklabels(ax, chLabels);
    xlabel(ax, 'Channel');
    ylabel(ax, 'Frequency [Hz]');
    title(ax, names{i});
end
exportgraphics(fig, OUT_PDF, 'ContentType', 'image', 'Resolution', 300);
%%
% 5.1

ranked = find(validFS(end, :));
[~, order] = sort(FS(end, ranked), 'descend');
ranked = ranked(order);

ranking = table(ranked', lookup.Channel(ranked), lookup.Frequency(ranked), FS(end, ranked)', ...
    mu(1, ranked)', mu(2, ranked)', repmat(nClass(1), numel(ranked), 1), repmat(nClass(2), numel(ranked), 1), ...
    FS(1:N_RUNS, ranked)', ...
    'VariableNames', {'Column', 'Channel', 'Frequency', 'Score', 'MeanHands', 'MeanFeet', 'NHands', 'NFeet', 'RunScores'});
disp(ranking(1:10, :));
%%
% 5.2 - 5.3

selCols = ranking.Column(1:N_SELECT)';
X_selected = X(:, selCols);
for k = 1:N_SELECT
    fprintf('Selected %d: %s %g Hz (column %d), pooled %.3f, runs %s\n', k, ...
        lookup.Channel{selCols(k)}, lookup.Frequency(selCols(k)), selCols(k), FS(end, selCols(k)), ...
        mat2str(FS(1:N_RUNS, selCols(k))', 3));
end

settings = struct('files', {MAT_FILES}, 'cues', cues, 'interval', 'cue onset -> end of 781, fixation excluded', ...
    'log', 'natural', 'minDen', MIN_DEN, 'nSelect', N_SELECT, 'f', f, 'chLabels', {chLabels}, ...
    'wlength', runs{1}.wlength, 'wshift', wshift, 'pshift', runs{1}.pshift, 'mlength', runs{1}.mlength);
selLookup = lookup(selCols, :);
save(OUT_MAT, 'X_selected', 'Ck', 'Tk', 'Rk', 'selCols', 'selLookup', 'FS', 'validFS', 'ranking', 'lookup', 'settings');
%%
% 6

colors = [0 0.45 0.74; 0.85 0.33 0.1];
fig2 = figure('Color', 'w', 'Position', [50 50 700 600]);
hold on;
for k = 1:2
    idx = Ck == cues(k);
    scatter(X_selected(idx, 1), X_selected(idx, 2), 8, colors(k, :), 'filled', 'MarkerFaceAlpha', 0.3, ...
        'DisplayName', sprintf('%d %s (n = %d)', cues(k), cueNames{k}, nnz(idx)));
end
hold off;
legend('Location', 'best');
xlabel(sprintf('ln PSD %s %g Hz', lookup.Channel{selCols(1)}, lookup.Frequency(selCols(1))));
ylabel(sprintf('ln PSD %s %g Hz', lookup.Channel{selCols(2)}, lookup.Frequency(selCols(2))));
title(sprintf('%s %g Hz vs %s %g Hz', lookup.Channel{selCols(1)}, lookup.Frequency(selCols(1)), ...
    lookup.Channel{selCols(2)}, lookup.Frequency(selCols(2))));
exportgraphics(fig2, OUT_PDF, 'ContentType', 'image', 'Resolution', 300, 'Append', true);
%%
% 7

assert(isequal(X_selected, X(:, selCols)));
assert(size(X_selected, 1) == numel(Ck) && numel(Ck) == numel(Tk) && numel(Tk) == numel(Rk));
fprintf('Saved %s and %s\n', OUT_PDF, OUT_MAT);
%%
% Interpretation
%
% A high Fisher score means the class means are far apart compared with the
% spread inside each class; a low score means the classes overlap. The score
% has no sign: at Cz 22-24 Hz hands has the higher log-PSD (-1.2 vs -2.7),
% i.e. feet imagery gives a beta ERD over the vertex, as seen in Lab06.
% The maps are consistent across runs: beta 22-24 Hz on Cz is the top region
% in all three runs (1.59, 1.35, 1.53), with a weaker mu (10-14 Hz) region on
% C1/C3 that is lower in run 3 (C3 12 Hz: 0.81, 1.03, 0.49).
% Selected: Cz 24 Hz (1.47) and Cz 22 Hz (1.20), the two highest pooled
% scores. They are neighbouring bins of the same channel and strongly
% correlated (see scatter), so together they add little. A less redundant
% alternative would be Cz 24 Hz + C1 12 Hz (third, 0.94).
% Limits: one subject; scores are computed per feature, so redundancy is
% not considered; overlapping windows are correlated, so 7143 windows are not
% 7143 independent samples (only 90 trials); the selection was made on all
% data and must be learned on training data only in a future evaluation.

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
