function [cellsBySegment, counts] = sequence_cell_peak_segments(dec, activity, tuning, edges)
%SEQUENCE_CELL_PEAK_SEGMENTS Assign sequence cells by mean delay activity.
% Activity is cells-by-bins-by-trials, with absolute indices as in the
% repository's decodingCore_seq. Edges are relative to the decoded bins.

if nargin < 4
    edges = [0 8.5 16.5 25];
end
validateattributes(edges, {'numeric'}, {'vector','real','finite'});
bins = dec.bins.bins;
assert(numel(edges) >= 2 && all(diff(edges) > 0) && edges(1) <= 1 && edges(end) >= numel(bins), ...
    'Segment edges must cover the full decoder window.');
trials = dec.cv.trialsForTrainingSet.combined;
assert(~isempty(trials) && ~isempty(bins), 'Provide a nonempty decoder training set.');
aOnly = tuning.passed.AW.Aonly(:) == 1;
xOnly = tuning.passed.AW.Xonly(:) == 1;
assert(numel(aOnly) == size(activity, 1) && numel(xOnly) == size(activity, 1), ...
    'Sequence-cell flags must agree with the activity rows.');
cellIds = find(aOnly | xOnly);
assert(~isempty(cellIds), 'No first-odor sequence cells were identified.');
meanTrace = mean(activity(cellIds, bins, trials), 3);
assert(all(isfinite(meanTrace), 'all'), 'Nonfinite activity in the selection window.');
[~, peakBin] = max(meanTrace, [], 2);
segmentIds = discretize(peakBin, edges);
cellsBySegment = cell(1, numel(edges) - 1);
for segment = 1:numel(cellsBySegment)
    cellsBySegment{segment} = cellIds(segmentIds == segment);
end
counts = cellfun(@numel, cellsBySegment);
end
