function results = load_ephys(manifestFile, outputDir, seed)
%LOAD_EPHYS Replay the Fig. 3 visualizations from SniffinHippo/load_ephys.m.
% See README.md for the input manifest, trial mapping, and archived settings.

if nargin < 3
    seed = 0;
end
validateattributes(seed, {'numeric'}, {'scalar','integer','>=',0,'<',2^32});
manifest = readtable(manifestFile, 'TextType','string');
required = ["session","lfp_mat","bcon_mat","dec_all_mat","trial_map"];
assert(all(ismember(required, string(manifest.Properties.VariableNames))), ...
    'Expected manifest columns session, lfp_mat, bcon_mat, dec_all_mat, trial_map.');
assert(height(manifest) >= 3 && numel(unique(manifest.session)) == height(manifest), ...
    'Provide at least three distinct sessions in the intended plot order.');
assert(~any(ismissing(manifest{:, required}), 'all'), 'Manifest fields must be filled.');
if ~isfolder(outputDir)
    mkdir(outputDir);
end

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(seed, 'twister');

nSessions = height(manifest);
x_r = zeros(50, 46);
x_s = zeros(50, 46);
[z_r, z_s, v_r, v_s, d_r, d_s] = deal(nan(25, nSessions));
[thetapower_mr, thetapower_ms, thetafre_mr, thetafre_ms] = deal(nan(nSessions, 1));
[thetapower_r, thetapower_s, vel_r, vel_s, dec_r, dec_s] = deal(zeros(0, 1));
[trialKeysRun, trialKeysSit] = deal(strings(0, 2));
[ex_trace_r, ex_trace_s] = deal([]);
bestRunning = -inf;
bestSitting = inf;
exampleIds = strings(2, 2);

% Archived plot semantics: MATLAB indices 4:8 and 11:35. The README
% records the physical coordinates and the original frequency labels.
frequencyRows = 4:8;
timeColumns = 11:35;
frequencyWeights = reshape(4:8, 1, [], 1);
for i = 1:nSessions
    [lfp, behaviorIds, binVelocity, allAccuracy, seqAccuracy] = readSession(manifest(i,:));
    delayPower = 10.^(lfp.spectrograms(:,frequencyRows,timeColumns) / 10);
    bandPower = reshape(sum(delayPower, 2), numel(behaviorIds), 25);
    trialPower = mean(bandPower, 2);
    assert(all(isfinite(trialPower)) && all(trialPower > 0), ...
        'Invalid theta power in session %s.', manifest.session(i));
    quantiles = quantile(trialPower, [0.01 0.99]);
    kept = trialPower > quantiles(1) & trialPower < quantiles(2);
    running = find(kept & lfp.running);
    sitting = find(kept & lfp.sitting);
    assert(~isempty(running) && ~isempty(sitting), ...
        'Both movement groups must survive the trim in session %s.', manifest.session(i));
    lower = min(trialPower(kept));
    span = max(trialPower(kept)) - lower;
    assert(span > 0, 'Degenerate theta range in session %s.', manifest.session(i));

    normalized = (bandPower - lower) / span;
    center = reshape(sum(delayPower .* frequencyWeights, 2), numel(behaviorIds), 25) ./ bandPower;
    z_r(:,i) = mean(normalized(running,:), 1).';
    z_s(:,i) = mean(normalized(sitting,:), 1).';
    v_r(:,i) = mean(binVelocity(running,1:end-1), 1).';
    v_s(:,i) = mean(binVelocity(sitting,1:end-1), 1).';
    d_r(:,i) = mean(seqAccuracy(running,:), 1).';
    d_s(:,i) = mean(seqAccuracy(sitting,:), 1).';

    runPower = mean(normalized(running,:), 2);
    sitPower = mean(normalized(sitting,:), 2);
    thetapower_mr(i) = mean(runPower);
    thetapower_ms(i) = mean(sitPower);
    thetafre_mr(i) = mean(center(running,:), 'all');
    thetafre_ms(i) = mean(center(sitting,:), 'all');
    thetapower_r = [thetapower_r; runPower];
    thetapower_s = [thetapower_s; sitPower];
    vel_r = [vel_r; mean(binVelocity(running,:), 2)];
    vel_s = [vel_s; mean(binVelocity(sitting,:), 2)];
    dec_r = [dec_r; mean(allAccuracy(running,:), 2)];
    dec_s = [dec_s; mean(allAccuracy(sitting,:), 2)];
    trialKeysRun = [trialKeysRun; repmat(manifest.session(i), numel(running), 1), string(behaviorIds(running))];
    trialKeysSit = [trialKeysSit; repmat(manifest.session(i), numel(sitting), 1), string(behaviorIds(sitting))];

    runSpectrum = reshape(mean(10.^(lfp.spectrograms(running,1:50,:)/10), 1), 50, 46);
    sitSpectrum = reshape(mean(10.^(lfp.spectrograms(sitting,1:50,:)/10), 1), 50, 46);
    baseline = min(sitSpectrum, [], 'all');
    scale = max(runSpectrum, [], 'all') - baseline;
    assert(isfinite(scale) && scale > 0, 'Degenerate spectrum in session %s.', manifest.session(i));
    x_r = x_r + (runSpectrum - baseline) / scale;
    x_s = x_s + (sitSpectrum - baseline) / scale;

    [highest, j] = max(runPower);
    if highest > bestRunning
        bestRunning = highest;
        row = running(j);
        ex_trace_r = lfp.all_trials_LFP(row,:);
        exampleIds(1,:) = [manifest.session(i), string(behaviorIds(row))];
    end
    [lowest, j] = min(sitPower);
    if lowest < bestSitting
        bestSitting = lowest;
        row = sitting(j);
        ex_trace_s = lfp.all_trials_LFP(row,:);
        exampleIds(2,:) = [manifest.session(i), string(behaviorIds(row))];
    end
end

% The original figures use a balanced trial subset for the trial-wise panels.
positiveSitting = vel_s > 0;
assert(sum(positiveSitting) >= 3 && sum(positiveSitting) <= numel(thetapower_r), ...
    'The trial-wise plots need at least three positive-speed non-running trials and as many running trials.');

p = get_p;

F = figure('Color','w');
subplot(4,4,[1 2])
plot(0:0.001:5,ex_trace_r(:,2500:7500)-mean(ex_trace_r(:,2500:7500)))
ylim([-0.05,0.05])
ylabel("Raw Signal")
subplot(4,4,[3 4])
ylim([-0.05,0.05])

plot(0:0.001:5,ex_trace_s(:,2500:7500)-mean(ex_trace_s(:,2500:7500)))
subplot(4,4,[5 6])

theta_filtered_r = theta_filter(ex_trace_r,1000);
plot(0:0.001:5,theta_filtered_r(2500:7500))
ylim([-0.05,0.05])

ylabel("Theta-filtered Signal")

subplot(4,4,[7 8])
theta_filtered_s = theta_filter(ex_trace_s,1000);
plot(0:0.001:5,theta_filtered_s(2500:7500));
ylim([-0.05,0.05])


subplot(4,4,[9 10 13 14])
title('Running trials')
imagesc(x_r./size(z_r,2),[0,1]);
xticks(3.5:5:46)
xticklabels(-1:7)
xlim([8.5,33.5])
xlabel('Time (s)')
ylabel('Frequency (Hz)')
ylim([0 40])



subplot(4,4,[11 12 15 16])
title('Sitting trials')
imagesc(x_s./size(z_r,2),[0,1]);
xticks(3.5:5:46)
xlim([8.5,33.5])
xticklabels(-1:7)
xlabel('Time (s)')
ylabel('Frequency (Hz)')
colorbar;
ylim([0 40])
saveas(F, fullfile(outputDir, 'Fig6_ephys_spectrgrams.pdf'));

F = figure('Color','w');

subplot(8,12,[1:3 13:15 25:27])
this_data = [thetafre_ms;thetafre_mr];
labels = categorical([repmat("Non-running",length(thetafre_ms),1);repmat("Running",length(thetafre_mr),1)]);
v = violinplot(this_data,labels);
v(1).ViolinColor = p.col.nonrunner; v(2).ViolinColor = p.col.runner; v(1).BoxColor = 'k'; v(2).BoxColor = 'k'; v(1).ViolinPlot.EdgeColor = 'none'; v(2).ViolinPlot.EdgeColor = 'none';
v(1).ScatterPlot.Marker = '.'; v(2).ScatterPlot.Marker = '.'; v(1).ScatterPlot.MarkerEdgeColor =  p.col.nonrunner; v(2).ScatterPlot.MarkerEdgeColor = p.col.runner; v(1).ScatterPlot.SizeData = 100; v(2).ScatterPlot.SizeData = 100;
v(1).BoxPlot.LineWidth = 1; v(2).BoxPlot.LineWidth = 1; v(1).WhiskerPlot.Color = 'none'; v(2).WhiskerPlot.Color = 'none';
v(1).MedianPlot.SizeData = 15; v(2).MedianPlot.SizeData = 15;
ylabel("Theta Frequency (Hz)")
ylim([6 7.3])
axis square;

subplot(8,12,[1:3 13:15 25:27]+3)
this_data = [thetapower_mr;thetapower_ms];
labels = categorical([repmat("Running",length(thetapower_mr),1); repmat("Non-running",length(thetapower_ms),1)]);
v = violinplot(this_data*100,labels);
v(1).ViolinColor = p.col.nonrunner; v(2).ViolinColor = p.col.runner; v(1).BoxColor = 'k'; v(2).BoxColor = 'k'; v(1).ViolinPlot.EdgeColor = 'none'; v(2).ViolinPlot.EdgeColor = 'none';
v(1).ScatterPlot.Marker = '.'; v(2).ScatterPlot.Marker = '.'; v(1).ScatterPlot.MarkerEdgeColor =  p.col.nonrunner; v(2).ScatterPlot.MarkerEdgeColor = p.col.runner; v(1).ScatterPlot.SizeData = 100; v(2).ScatterPlot.SizeData = 100;
v(1).BoxPlot.LineWidth = 1; v(2).BoxPlot.LineWidth = 1; v(1).WhiskerPlot.Color = 'none'; v(2).WhiskerPlot.Color = 'none';
v(1).MedianPlot.SizeData = 15; v(2).MedianPlot.SizeData = 15;
ylabel("Normalized Theta Power (%)")
ytickformat('percentage')
axis square;
ylim([20 60])
pf = ranksum(thetafre_mr,thetafre_ms);
pp = ranksum(thetapower_mr,thetapower_ms);


subplot(8,12,[1:3 13:15 25:27]+6)

this_data_x_nonrunning = thetapower_s(positiveSitting)'*100;
this_data_y_nonrunning = vel_s(positiveSitting)';
idx = randperm(length(thetapower_r),sum(positiveSitting));
this_data_x_running = thetapower_r(idx)'*100;
this_data_y_running = vel_r(idx)';
this_data_x = [this_data_x_nonrunning;this_data_x_running];
this_data_y = [this_data_y_nonrunning;this_data_y_running];

scatter(this_data_x_nonrunning(:),this_data_y_nonrunning(:),'.','SizeData',30,'MarkerEdgeColor',p.col.nonrunner);hold on;
scatter(this_data_x_running(:),this_data_y_running(:),'.','SizeData',30,'MarkerEdgeColor',p.col.runner);hold on;
[pv_corr_r_nonrunning,pv_corr_p_nonrunning] = fitLine(this_data_x_nonrunning(:),this_data_y_nonrunning(:),p.col.nonrunner);hold on;
[pv_corr_r_running,pv_corr_p_running] = fitLine(this_data_x_running(:),this_data_y_running(:),p.col.runner);hold on;
[pv_corr_r,pv_corr_p] = fitLine(this_data_x(:),this_data_y(:),'k');

xlabel("Normalized Theta Power (%)")
xtickformat('percentage')
ylabel('Velocity (cm/s)')
title("Trial-wise Correlation")
axis square


subplot(8,12,[1:3 13:15 25:27]+9)

this_data_x_nonrunning = thetapower_s(positiveSitting)'*100;
this_data_y_nonrunning = dec_s(positiveSitting)'*100;
this_data_x_running = thetapower_r(idx)'*100;
this_data_y_running = dec_r(idx)'*100;
this_data_x = [this_data_x_nonrunning;this_data_x_running];
this_data_y = [this_data_y_nonrunning;this_data_y_running];

scatter(this_data_x_nonrunning(:),this_data_y_nonrunning(:),'.','SizeData',30,'MarkerEdgeColor',p.col.nonrunner);hold on;
scatter(this_data_x_running(:),this_data_y_running(:),'.','SizeData',30,'MarkerEdgeColor',p.col.runner);hold on;
[pd_corr_r_nonrunning,pd_corr_p_nonrunning] = fitLine(this_data_x_nonrunning(:),this_data_y_nonrunning(:),p.col.nonrunner);hold on;
[pd_corr_r_running,pd_corr_p_running] = fitLine(this_data_x_running(:),this_data_y_running(:),p.col.runner);hold on;
[pd_corr_r,pd_corr_p] = fitLine(this_data_x(:),this_data_y(:),'k');


xlabel("Normalized Theta Power (%)")
ytickformat('percentage')
xtickformat('percentage')
ylabel('Decoding Accuracy')
title("Trial-wise Correlation")
axis square
results.trialwise.r = [pv_corr_r_nonrunning, pv_corr_r_running, pv_corr_r; ...
    pd_corr_r_nonrunning, pd_corr_r_running, pd_corr_r];
results.trialwise.p = [pv_corr_p_nonrunning, pv_corr_p_running, pv_corr_p; ...
    pd_corr_p_nonrunning, pd_corr_p_running, pd_corr_p];
x = 0.2:0.2:5;   % 25 bins center
alpha = 0.05;

subplot(8,12,[37:40 49:52])
shadedErrorBar(x, mean(v_r,2), nansem(v_r,2), 'lineProps', p.col.runner); hold on;
shadedErrorBar(x, mean(v_s,2), nansem(v_s,2), 'lineProps', p.col.nonrunner); hold on;
ylabel('Velocity(cm/s)'); xlabel('Time(s)')
addSigStarsTop(x, v_r, v_s, alpha);

subplot(8,12,[37:40 49:52]+4)
shadedErrorBar(x, mean(z_r*100,2), nansem(z_r*100,2), 'lineProps', p.col.runner); hold on;
shadedErrorBar(x, mean(z_s*100,2), nansem(z_s*100,2), 'lineProps', p.col.nonrunner); hold on;
ylabel("Normalized Theta Power (%)"); xlabel('Time(s)')
ytickformat('percentage')
addSigStarsTop(x, z_r*100, z_s*100, alpha);

subplot(8,12,[37:40 49:52]+8)
shadedErrorBar(x, mean(d_r*100,2), nansem(d_r*100,2), 'lineProps', p.col.runner); hold on;
shadedErrorBar(x, mean(d_s*100,2), nansem(d_s*100,2), 'lineProps', p.col.nonrunner); hold on;
ylabel('Decoding Accuracy(%)'); xlabel('Time(s)')
ytickformat('percentage')
addSigStarsTop(x, d_r*100, d_s*100, alpha);





subplot(8,12,[1:3 13:15 25:27]+60)

this_data_x_nonrunning = z_s(:,:)*100;
this_data_y_nonrunning = v_s(:,:);
this_data_x_running = z_r(:,:)*100;
this_data_y_running = v_r(:,:);
this_data_x = [this_data_x_nonrunning(:);this_data_x_running(:)];
this_data_y = [this_data_y_nonrunning(:);this_data_y_running(:)];

yline(50,'k:');
scatter(this_data_x_nonrunning(:),this_data_y_nonrunning(:),'.','SizeData',30,'MarkerEdgeColor',p.col.nonrunner);hold on;
scatter(this_data_x_running(:),this_data_y_running(:),'.','SizeData',30,'MarkerEdgeColor',p.col.runner);hold on;
[pv_corr_r_nonrunning,pv_corr_p_nonrunning] = fitLine(this_data_x_nonrunning(:),this_data_y_nonrunning(:),p.col.nonrunner);hold on;
[pv_corr_r_running,pv_corr_p_running] = fitLine(this_data_x_running(:),this_data_y_running(:),p.col.runner);hold on;
[pv_corr_r,pv_corr_p] = fitLine(this_data_x(:),this_data_y(:),'k');

xlim([0,100])
xlabel("Normalized Theta Power (%)")
xtickformat('percentage')
ylabel('Velocity (cm/s)')
title("Bin-wise Correlation")
axis square

subplot(8,12,[1:3 13:15 25:27]+63)
pv_corr_rr = zeros(1,nSessions);
pv_corr_rs = zeros(1,nSessions);
for i = 1:size(z_r,2)
    pv_corr_rr(i) = corr(z_r(:,i)*100,v_r(:,i),'Type','Pearson','Rows','Complete');
    pv_corr_rs(i) = corr(z_s(:,i)*100,v_s(:,i),'Type','Pearson','Rows','Complete');
end
this_data = [pv_corr_rs';pv_corr_rr'];
labels = categorical([repmat("Non-running",length(pv_corr_rs),1);repmat("Running",length(pv_corr_rr),1)]);
v = violinplot(this_data,labels);
v(1).ViolinColor = p.col.nonrunner; v(2).ViolinColor = p.col.runner; v(1).BoxColor = 'k'; v(2).BoxColor = 'k'; v(1).ViolinPlot.EdgeColor = 'none'; v(2).ViolinPlot.EdgeColor = 'none';
v(1).ScatterPlot.Marker = '.'; v(2).ScatterPlot.Marker = '.'; v(1).ScatterPlot.MarkerEdgeColor =  p.col.nonrunner; v(2).ScatterPlot.MarkerEdgeColor = p.col.runner; v(1).ScatterPlot.SizeData = 100; v(2).ScatterPlot.SizeData = 100;
v(1).BoxPlot.LineWidth = 1; v(2).BoxPlot.LineWidth = 1; v(1).WhiskerPlot.Color = 'none'; v(2).WhiskerPlot.Color = 'none';
v(1).MedianPlot.SizeData = 15; v(2).MedianPlot.SizeData = 15;
axis square;
ylim([-0.5,1.0])
ppvc = ranksum(pv_corr_rr,pv_corr_rs);
ylabel("r_{Velocity-Thetapower}")

subplot(8,12,[1:3 13:15 25:27]+66)
this_data_x_nonrunning = z_s(:,:)*100;
this_data_y_nonrunning = d_s(:)*100;
this_data_x_running = z_r(:,:)*100;
this_data_y_running = d_r(:)*100;
this_data_x = [this_data_x_nonrunning(:);this_data_x_running(:)];
this_data_y = [this_data_y_nonrunning;this_data_y_running];

yline(50,'k:');
scatter(this_data_x_nonrunning(:),this_data_y_nonrunning(:),'.','SizeData',30,'MarkerEdgeColor',p.col.nonrunner);hold on;
scatter(this_data_x_running(:),this_data_y_running(:),'.','SizeData',30,'MarkerEdgeColor',p.col.runner);hold on;
[pd_corr_r_nonrunning,pd_corr_p_nonrunning] = fitLine(this_data_x_nonrunning(:),this_data_y_nonrunning(:),p.col.nonrunner);hold on;
[pd_corr_r_running,pd_corr_p_running] = fitLine(this_data_x_running(:),this_data_y_running(:),p.col.runner);hold on;
[pd_corr_r,pd_corr_p] = fitLine(this_data_x(:),this_data_y(:),'k');

xlim([0,100])
xlabel("Normalized Theta Power (%)")
ytickformat('percentage')
xtickformat('percentage')
ylabel('Decoding Accuracy')
title("Bin-wise Correlation")
axis square

subplot(8,12,[1:3 13:15 25:27]+69)
pd_corr_rr = zeros(1,nSessions);
pd_corr_rs = zeros(1,nSessions);
for i = 1:size(z_r,2)
    pd_corr_rr(i) = corr(z_r(:,i)*100,d_r(:,i),'Type','Pearson','Rows','Complete');
    pd_corr_rs(i) = corr(z_s(:,i)*100,d_s(:,i),'Type','Pearson','Rows','Complete');
end
this_data = [pd_corr_rr';pd_corr_rs'];
labels = categorical([repmat("Running",length(pd_corr_rr),1);repmat("Non-running",length(pd_corr_rs),1)]);
v = violinplot(this_data,labels);
v(1).ViolinColor = p.col.nonrunner; v(2).ViolinColor = p.col.runner; v(1).BoxColor = 'k'; v(2).BoxColor = 'k'; v(1).ViolinPlot.EdgeColor = 'none'; v(2).ViolinPlot.EdgeColor = 'none';
v(1).ScatterPlot.Marker = '.'; v(2).ScatterPlot.Marker = '.'; v(1).ScatterPlot.MarkerEdgeColor =  p.col.nonrunner; v(2).ScatterPlot.MarkerEdgeColor = p.col.runner; v(1).ScatterPlot.SizeData = 100; v(2).ScatterPlot.SizeData = 100;
v(1).BoxPlot.LineWidth = 1; v(2).BoxPlot.LineWidth = 1; v(1).WhiskerPlot.Color = 'none'; v(2).WhiskerPlot.Color = 'none';
v(1).MedianPlot.SizeData = 15; v(2).MedianPlot.SizeData = 15;
ylabel("r_{DecodingAcc-Thetapower}")
axis square;
ylim([-0.5,1.0])
ppdc = ranksum(pd_corr_rr,pd_corr_rs);

ha = findall(gcf,'Type','axes');

for k = 1:length(ha)
    outer = ha(k).OuterPosition;

    outer(2) = outer(2) + 0.03;   % ?
    outer(4) = outer(4) - 0.05;   % ?
    outer(1) = outer(1) + 0.05;   % ?
    outer(3) = outer(3) - 0.05;   % ?

    ha(k).OuterPosition = outer;
end

saveas(F, fullfile(outputDir, 'Fig6_ephys_binwise-correlation.pdf'));

results.seed = seed;
results.sessions = manifest.session;
results.exampleTrials = exampleIds;
results.trialwise.nonRunning = trialKeysSit(positiveSitting,:);
results.trialwise.running = trialKeysRun(idx,:);
results.binwise.r = [pv_corr_r_nonrunning, pv_corr_r_running, pv_corr_r; ...
    pd_corr_r_nonrunning, pd_corr_r_running, pd_corr_r];
results.binwise.p = [pv_corr_p_nonrunning, pv_corr_p_running, pv_corr_p; ...
    pd_corr_p_nonrunning, pd_corr_p_running, pd_corr_p];
results.binwise.rPerSession = [pv_corr_rs(:), pv_corr_rr(:), pd_corr_rs(:), pd_corr_rr(:)];
results.sessionRankSum.p = [pp, pf, ppvc, ppdc];
save(fullfile(outputDir, 'Fig3_replay_statistics.mat'), 'results');
end

function [lfp, behaviorIds, binVelocity, allAccuracy, seqAccuracy] = readSession(row)
lfp = load(row.lfp_mat);
behavior = load(row.bcon_mat, 'bcon');
decoderFile = load(row.dec_all_mat, 'dec_all');
decoder = decoderFile.dec_all;
mapping = readtable(row.trial_map);
n = size(lfp.spectrograms, 1);
assert(lfp.SR == 1000 && lfp.TRIAL_START_OFFSET == 2.5 && size(lfp.spectrograms, 3) == 46 ...
    && size(lfp.spectrograms, 2) >= 50 && size(lfp.all_trials_LFP, 2) >= 7500, ...
    'Expected the 1 kHz, 46-column archived LFP format for %s.', row.session);
assert(all(abs(lfp.spectrogram_times(11:35) - (0:0.2:4.8).') < 1e-8) ...
    && isequal(lfp.spectrogram_frequencies(4:8), (3:7).'), ...
    'Unexpected archived spectrogram coordinates for %s.', row.session);

lfpRows = mapping.lfp_row;
behaviorIds = mapping.behavior_trial_id;
validateattributes(lfpRows, {'numeric'}, {'column','nonempty','integer','>=',1,'<=',n});
velocity = behavior.bcon.binwise_AW.velocity;
validateattributes(behaviorIds, {'numeric'}, {'column','integer','>=',1,'<=',size(velocity,1)});
assert(numel(unique(lfpRows)) == numel(lfpRows) && numel(unique(behaviorIds)) == numel(behaviorIds), ...
    'Each row and behavioral trial ID must be used at most once in %s.', row.session);
[lfpRows, order] = sort(lfpRows);
behaviorIds = behaviorIds(order);
decoderIds = decoder.cv.trialsForTrainingSet.combined(:);
allAccuracy = decoder.analysis.trainingSet.typeDecodingCorrect;
seqAccuracy = decoder.analysis.trainingSet_seq.typeDecodingCorrect;
assert(numel(unique(decoderIds)) == numel(decoderIds) ...
    && size(allAccuracy,1) == numel(decoderIds) && size(seqAccuracy,1) == numel(decoderIds), ...
    'Decoder training IDs and accuracy rows disagree in %s.', row.session);
[found, decoderRows] = ismember(behaviorIds, decoderIds);
assert(all(found), 'Some mapped trials are absent from the decoder training set for %s.', row.session);

binVelocity = velocity(behaviorIds,:);
assert(size(binVelocity, 2) == 26, 'Expected 26 velocity columns for %s.', row.session);
allAccuracy = allAccuracy(decoderRows,:);
seqAccuracy = seqAccuracy(decoderRows,:);
assert(size(allAccuracy, 2) == 25 && size(seqAccuracy, 2) == 25, ...
    'Expected 25 all-cell and sequence-cell decoding columns for %s.', row.session);
assert(all(isfinite(binVelocity), 'all') && all(isfinite(allAccuracy), 'all') ...
    && all(isfinite(seqAccuracy), 'all'), 'Incomplete velocity or decoder input for %s.', row.session);
lfp.running = ismember(lfpRows, lfp.running_trials_indices(:) + 1);
lfp.sitting = ismember(lfpRows, lfp.sitting_trials_indices(:) + 1);
assert(all(xor(lfp.running, lfp.sitting)), 'Each mapped trial needs exactly one running category in %s.', row.session);
lfp.spectrograms = lfp.spectrograms(lfpRows,:,:);
lfp.all_trials_LFP = lfp.all_trials_LFP(lfpRows,:);
end
