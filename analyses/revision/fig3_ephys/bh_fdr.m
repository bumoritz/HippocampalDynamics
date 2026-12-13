function sig = bh_fdr(p, q)
% Benjamini–Hochberg FDR
    [ps, idx] = sort(p(:));
    m = numel(ps);
    thr = (1:m)'/m * q;
    k = find(ps <= thr, 1, 'last');
    sig = false(size(p));
    if ~isempty(k)
        sig(idx(1:k)) = true;
    end
end
