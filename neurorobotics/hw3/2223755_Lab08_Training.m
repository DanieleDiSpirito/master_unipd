clear; close all; clc;

%% Configuration

CAL_MAT = 'calibration_features.mat';
OUT_MODEL = '2223755_Lab08_decoder.mat';

cues = [773 771];
cueNames = {'both hands', 'both feet'};
N_SELECT = 2;
MIN_DEN = 1e-10; % Fisher denominator below this -> feature not valid

%% 2.1

cal = load(CAL_MAT);
nRuns = max(cal.Rk);
fprintf('Calibration: %d windows, %d features, %d runs\n', size(cal.X, 1), size(cal.X, 2), nRuns);

for i = 1:nRuns
    Fi = fisherScore(cal.X(cal.Rk == i, :), cal.Ck(cal.Rk == i), cues, MIN_DEN);
    [m, j] = max(Fi);
    fprintf(' - run %d: best %s %g Hz (%.3f)\n', i, cal.lookup.Channel{j}, cal.lookup.Frequency(j), m);
end

[FS, mu, nClass, valid] = fisherScore(cal.X, cal.Ck, cues, MIN_DEN);
fprintf('Invalid features: %d\n', nnz(~valid));

ranked = find(valid);
[~, order] = sort(FS(ranked), 'descend');
ranked = ranked(order);
ranking = table(ranked', cal.lookup.Channel(ranked), cal.lookup.Frequency(ranked), FS(ranked)', ...
    mu(1, ranked)', mu(2, ranked)', 'VariableNames', {'Column', 'Channel', 'Frequency', 'Score', 'MeanHands', 'MeanFeet'});
disp(ranking(1:10, :));

selCols = ranked(1:N_SELECT);
selLookup = cal.lookup(selCols, :);
for k = 1:N_SELECT
    fprintf('Selected %d: %s %g Hz (column %d, score %.3f)\n', k, selLookup.Channel{k}, selLookup.Frequency(k), selCols(k), FS(selCols(k)));
end

%% 2.2

Xsel = cal.X(:, selCols);
model = fitcdiscr(Xsel, cal.Ck, 'DiscrimType', 'linear', 'Prior', 'uniform');

pred = resubPredict(model);
fprintf('Calibration accuracy (diagnostic, same windows): %.1f%%\n', 100 * mean(pred == cal.Ck));
fprintf('Class names: %s, priors: %s\n', mat2str(model.ClassNames'), mat2str(model.Prior));

%% 2.3

settings = cal.settings;
classNames = model.ClassNames;
lookup = cal.lookup;
save(OUT_MODEL, 'model', 'selCols', 'selLookup', 'classNames', 'cues', 'cueNames', 'settings', ...
    'lookup', 'FS', 'valid', 'ranking', 'N_SELECT', 'MIN_DEN');
fprintf('Saved %s\n', OUT_MODEL);

%% Local functions

function [F, mu, n, valid] = fisherScore(X, Ck, cues, minDen)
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
