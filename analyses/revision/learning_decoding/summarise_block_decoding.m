function result = summarise_block_decoding(blocks, binTimes)
%SUMMARISE_BLOCK_DECODING Quantify accuracy profiles across learning blocks.
% Each cell contains the trials-by-delay-bins decoding accuracy matrix for
% one block, ordered across one switch. Entries are fractions from 0 to 1
% or NaN for missing observations. binTimes holds the bin centers in seconds.

validateattributes(blocks, {'cell'}, {'vector', 'numel', 13});
validateattributes(binTimes, {'numeric'}, {'vector', 'real', 'finite', 'nonempty'});
binTimes = double(binTimes(:));
if numel(binTimes) < 2 || any(diff(binTimes) <= 0)
    error('summarise_block_decoding:InvalidTime', 'Supply strictly increasing delay-bin centers.');
end

profiles = nan(numel(blocks), numel(binTimes));
slopes = nan(numel(blocks), 1);
for block = 1:numel(blocks)
    accuracy = blocks{block};
    validateattributes(accuracy, {'numeric', 'logical'}, {'2d', 'real', 'nonempty', 'ncols', numel(binTimes)});
    if any(isinf(accuracy(:)) | accuracy(:) < 0 | accuracy(:) > 1)
        error('summarise_block_decoding:InvalidAccuracy', 'Block %d must contain fractions or NaNs.', block);
    end
    profiles(block, :) = mean(double(accuracy), 1, 'omitnan');
    finite = isfinite(profiles(block, :));
    if nnz(finite) < 2
        error('summarise_block_decoding:MissingBins', 'Block %d has fewer than two valid bins.', block);
    end
    coefficients = polyfit(binTimes(finite), profiles(block, finite).', 1);
    slopes(block) = coefficients(1);
end

firstThree = mean(profiles(1:3, :), 1, 'omitnan');
lastThree = mean(profiles(end-2:end, :), 1, 'omitnan');
correlation = corrcoef(firstThree, lastThree, 'Rows', 'complete');
result.accuracyByBlock = profiles;
result.firstBlock = profiles(1, :);
result.lastBlock = profiles(end, :);
result.firstThreeMean = firstThree;
result.lastThreeMean = lastThree;
result.dissimilarity = 1 - correlation(1, 2);
result.slopeFractionPerSecond = slopes;
end
