function [byBin, byEpoch] = summarise_matched_decoding(repeats)
%SUMMARISE_MATCHED_DECODING Summarize one animal's repeated matched decoders.
% Return a 25-bin profile and a three-epoch profile in accuracy fractions.

validateattributes(repeats, {'cell'}, {'vector','nonempty'});
curves = nan(numel(repeats), 25);
for i = 1:numel(repeats)
    accuracy = repeats{i}.analysis.trainingSet_seq.typeDecodingCorrect;
    validateattributes(accuracy, {'numeric','logical'}, {'real','nonempty','2d','ncols',25});
    curves(i,:) = mean(double(accuracy), 1, 'omitnan');
end
byBin = mean(curves, 1, 'omitnan');
% Follow the historical quantification in Fig2_ExampleDecoding_micegroup.m.
byEpoch = [mean(byBin(1:8), 'omitnan'), mean(byBin(9:16), 'omitnan'), mean(byBin(17:24), 'omitnan')];
end
