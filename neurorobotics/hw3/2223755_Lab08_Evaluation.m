clear; close all; clc;

%% Configuration

EVA_MAT = 'evaluation_features.mat';
MODEL_MAT = '2223755_Lab08_decoder.mat';
OUT_PDF = '2223755_Lab08.pdf';

ALPHA = 0.03;   % per update (one update every wshift)
TH_LOW = 0.2;   % D <= TH_LOW  -> both feet
TH_HIGH = 0.8;  % D >= TH_HIGH -> both hands
D0 = 0.5;
EXAMPLE_RUN = 1;   % evaluation trial shown in the figure
EXAMPLE_TRIAL = 1;

%% 3.1

dec = load(MODEL_MAT);
eva = load(EVA_MAT);

assert(isequal(eva.lookup, dec.lookup), 'Different features in calibration and evaluation');
params = {'wlength', 'wshift', 'pshift', 'mlength', 'winconv', 'samplerate', 'f', 'chLabels', 'log'};
for k = 1:numel(params)
    assert(isequal(eva.settings.(params{k}), dec.settings.(params{k})), 'Different %s', params{k});
end
assert(isempty(intersect(eva.settings.files, dec.settings.files)));
wshift = dec.settings.wshift;
cues = dec.cues;
cueNames = dec.cueNames;

Xsel = eva.X(:, dec.selCols);
[pred, post] = predict(dec.model, Xsel);

featNames = strjoin(compose('%s %g Hz', string(dec.selLookup.Channel), dec.selLookup.Frequency), ' + ');
fprintf('Features: %s (columns %s)\n', featNames, mat2str(dec.selCols));

%% 3.2

disp(dec.model.ClassNames');
hCol = find(dec.model.ClassNames == 773);
assert(isscalar(hCol));
assert(all(isfinite(post(:))) && all(post(:) >= 0 & post(:) <= 1) && all(abs(sum(post, 2) - 1) < 1e-6));
fprintf('Posterior column %d = 773 both hands\n', hCol);

%% 3.3

nWinClass = [nnz(eva.Ck == 773) nnz(eva.Ck == 771)];
nTrialClass = [nnz(eva.TRIALS.Class == 773) nnz(eva.TRIALS.Class == 771)];
winAcc = [100 * mean(pred == eva.Ck), ...
          100 * mean(pred(eva.Ck == 773) == 773), ...
          100 * mean(pred(eva.Ck == 771) == 771)];
fprintf('Evaluation window accuracy: overall %.1f%% (%d windows, %d trials)\n', winAcc(1), numel(pred), height(eva.TRIALS));
fprintf(' - both hands %.1f%% (%d windows, %d trials)\n', winAcc(2), nWinClass(1), nTrialClass(1));
fprintf(' - both feet %.1f%% (%d windows, %d trials)\n', winAcc(3), nWinClass(2), nTrialClass(2));

%% 4

pp = post(:, hCol); % P(both hands | features)
fprintf('Control: alpha %g, thresholds %g / %g, D(0) = %g, one update every %g s\n', ALPHA, TH_LOW, TH_HIGH, D0, wshift);

%% 5

nTr = height(eva.TRIALS);
decision = zeros(nTr, 1);  % first crossing, 0 = none
forced = zeros(nTr, 1);    % without rejection
crossWin = NaN(nTr, 1);
crossTime = NaN(nTr, 1);
traj = cell(nTr, 1);

for j = 1:nTr
    r = eva.TRIALS.Run(j);
    tr = eva.TRIALS.Trial(j);
    rows = find(eva.Rk == r & eva.Tk == tr & eva.Pk == 2);
    [~, o] = sort(eva.Wk(rows));
    rows = rows(o);
    assert(isequal(eva.Wk(rows)', eva.TRIALS.FbStart(j):eva.TRIALS.FbEnd(j)));

    D = D0;
    Dt = zeros(numel(rows), 1);
    for k = 1:numel(rows)
        D = ALPHA * pp(rows(k)) + (1 - ALPHA) * D;
        Dt(k) = D;
        if decision(j) == 0
            if D >= TH_HIGH
                decision(j) = 773;
                crossWin(j) = k;
            elseif D <= TH_LOW
                decision(j) = 771;
                crossWin(j) = k;
            end
        end
    end
    crossTime(j) = (crossWin(j) - 1) * wshift; % window k is (k-1)*wshift s after feedback onset

    if decision(j) ~= 0
        forced(j) = decision(j);
    elseif D >= 0.5
        forced(j) = 773;
    else
        forced(j) = 771;
    end
    traj{j} = [pp(rows) Dt];
end

results = table(eva.TRIALS.Run, eva.TRIALS.Trial, eva.TRIALS.Class, decision, forced, crossWin, crossTime, ...
    'VariableNames', {'Run', 'Trial', 'Class', 'Decision', 'Forced', 'CrossWin', 'CrossTime'});

%% 6

groups = {true(nTr, 1), results.Class == 773, results.Class == 771};
groupNames = {'overall', 'both hands', 'both feet'};
accForced = zeros(1, 3);
accAcc = zeros(1, 3);
coverage = zeros(1, 3);
correctAll = zeros(1, 3);
for g = 1:3
    idx = groups{g};
    N = nnz(idx);
    Nacc = nnz(idx & results.Decision ~= 0);
    Cacc = nnz(idx & results.Decision == results.Class);
    Cforced = nnz(idx & results.Forced == results.Class);
    accForced(g) = 100 * Cforced / N;
    if Nacc > 0
        accAcc(g) = 100 * Cacc / Nacc;
    else
        accAcc(g) = NaN;
    end
    coverage(g) = 100 * Nacc / N;
    correctAll(g) = 100 * Cacc / N;
    fprintf('%s: N %d, accepted %d, correct accepted %d, correct forced %d\n', groupNames{g}, N, Nacc, Cacc, Cforced);
    fprintf('   without rejection %.1f%%, accepted %.1f%%, coverage %.1f%%, rejection %.1f%%, correct accepted / all %.1f%%\n', ...
        accForced(g), accAcc(g), coverage(g), 100 - coverage(g), correctAll(g));
end
fprintf('Median decision time: %.2f s\n', median(results.CrossTime, 'omitnan'));

% figure
fig = figure('Color', 'w', 'Position', [50 50 1400 950]);
blue = [0 0.447 0.741];
winLabels = {sprintf('overall (%d)', numel(pred)), sprintf('both hands (%d)', nWinClass(1)), ...
    sprintf('both feet (%d)', nWinClass(2))};
trialLabels = {sprintf('overall (%d)', nTr), sprintf('both hands (%d)', nTrialClass(1)), ...
    sprintf('both feet (%d)', nTrialClass(2))};

subplot(2, 2, 1);
bar(winAcc, 'FaceColor', blue);
grid on;
ylim([0 100]);
xticklabels(winLabels);
xlabel('true class (n windows)');
ylabel('accuracy [%]');
title('Single sample accuracy on test set');

subplot(2, 2, 2);
j = find(results.Run == EXAMPLE_RUN & results.Trial == EXAMPLE_TRIAL);
tt = (0:size(traj{j}, 1) - 1) * wshift;
plot(tt, traj{j}(:, 1), 'd', 'Color', [0.5 0.5 0.5], 'MarkerSize', 4, 'DisplayName', 'raw prob pp(t)');
hold on;
plot(tt, traj{j}(:, 2), 'k', 'LineWidth', 1.5, 'DisplayName', sprintf('integrated prob D(t), \\alpha = %g', ALPHA));
yline(TH_HIGH, 'Color', [0.4 0.4 0.4], 'Label', 'Th_1 (both hands)', 'LabelHorizontalAlignment', 'left', 'DisplayName', sprintf('Th_1 = %.1f', TH_HIGH));
yline(TH_LOW, 'Color', [0.4 0.4 0.4], 'Label', 'Th_2 (both feet)', 'LabelHorizontalAlignment', 'left', 'DisplayName', sprintf('Th_2 = %.1f', TH_LOW));
yline(0.5, '--', 'Color', [0.6 0.6 0.6], 'DisplayName', 'neutral 0.5');
decText = 'no decision';
if results.Decision(j) ~= 0
    decText = sprintf('decision %s', cueNames{cues == results.Decision(j)});
    plot(results.CrossTime(j), traj{j}(results.CrossWin(j), 2), 'ro', 'MarkerFaceColor', 'r', ...
        'DisplayName', sprintf('decision at %.2f s', results.CrossTime(j)));
end
hold off;
grid on;
ylim([0 1]);
xlim([0 tt(end)]);
xlabel('time from feedback onset [s]');
ylabel('probability/control (both hands)');
legend('Location', 'southeast');
title({sprintf('Trial %d/%d - Class %s - %s', j, nTr, cueNames{cues == results.Class(j)}, decText), featNames});

subplot(2, 2, 3);
b = bar([accForced; accAcc]');
b(1).FaceColor = blue;
b(2).FaceColor = [0.3 0.75 0.93];
b(1).DisplayName = 'without rejection';
b(2).DisplayName = 'with rejection (accepted trials)';
for g = find(isnan(accAcc))
    text(b(2).XEndPoints(g), 5, 'N/A', 'HorizontalAlignment', 'center');
end
grid on;
ylim([0 100]);
xticklabels(trialLabels);
xlabel('true class (n trials)');
ylabel('accuracy [%]');
legend('Location', 'southoutside', 'Orientation', 'horizontal');
title('Trial accuracy on test set');

subplot(2, 2, 4);
b = bar([coverage; 100 - coverage]');
b(1).FaceColor = blue;
b(2).FaceColor = [0.7 0.7 0.7];
b(1).DisplayName = 'coverage';
b(2).DisplayName = 'rejection rate';
grid on;
ylim([0 100]);
xticklabels(trialLabels);
xlabel('true class (n trials)');
ylabel('trials [%]');
legend('Location', 'southoutside', 'Orientation', 'horizontal');
title(sprintf('Coverage on test set (Th_2 = %.1f, Th_1 = %.1f, \\alpha = %g)', TH_LOW, TH_HIGH, ALPHA));

exportgraphics(fig, OUT_PDF, 'ContentType', 'vector');
fprintf('Saved %s\n', OUT_PDF);

%% Interpretation

% Single windows are right 71.8% of the time (hands 67.5%, feet 78.7%), so pp is noisy.
% With alpha = 0.03, D moves slowly (median decision after 4.06 s): only 40% of trials reach a threshold.
% Those are 87.5% correct, but forcing a decision from the final D gives 92.5% on all 80 trials.
% So here rejection costs a lot of coverage and does not buy accuracy; a bigger alpha or closer
% thresholds would decide more often, at the price of more errors (to be tuned on calibration only).
