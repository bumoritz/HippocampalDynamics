function dec = decode_matched_sequence_cells(dec, activity, prop, p, tuning, cellsBySegment, target, seed)
%DECODE_MATCHED_SEQUENCE_CELLS Reuse the existing decoder on matched cells.
% Supply the same target to each animal and each delay segment. One call
% produces one repeat with its selected cells and original CV trial IDs.

validateattributes(target, {'numeric'}, {'scalar','positive','integer'});
validateattributes(seed, {'numeric'}, {'scalar','integer','>=',0,'<',2^32});
assert(iscell(cellsBySegment) && ~isempty(cellsBySegment) ...
    && all(cellfun(@numel, cellsBySegment) >= target), 'Insufficient cells for the common target.');
allIds = vertcat(cellsBySegment{:});
validateattributes(allIds, {'numeric'}, {'column','integer','>=',1,'<=',size(activity,1)});
assert(numel(unique(allIds)) == numel(allIds), 'Peak groups must be disjoint.');

stream = RandStream('mt19937ar','Seed',seed);
kept = zeros(target, numel(cellsBySegment));
for segment = 1:numel(cellsBySegment)
    ids = cellsBySegment{segment};
    kept(:,segment) = ids(randperm(stream, numel(ids), target));
end

aOnly = tuning.passed.AW.Aonly(:) == 1;
xOnly = tuning.passed.AW.Xonly(:) == 1;
assert(all(aOnly(kept(:)) | xOnly(kept(:))), 'Matched IDs must be first-odor sequence cells.');
mask = false(size(activity, 1), 1);
mask(kept(:)) = true;
tuning.passed.AW.Aonly = aOnly & mask;
tuning.passed.AW.Xonly = xOnly & ~aOnly & mask;
[dec, ~] = decodingCore_seq(dec, activity, prop, p, false, tuning);
dec.analysis.trainingSet_seq = analyseDecoding(dec, 'trainingSet', 1:dec.cv.numTrials_trainingSet, p, true);
dec.cell_idx = sort(kept(:));
dec.num_cells_each_bin = target;
dec.matchedSelection.cellsBySegment = kept;
dec.matchedSelection.seed = seed;
end
