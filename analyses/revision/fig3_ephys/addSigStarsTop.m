%% ===== helper functions (put at end of your script, or separate .m file) =====
function addSigStarsTop(x, A, B, q)
% x: 1x25
% A,B: 25x7 (paired across columns)
% q: FDR level (e.g., 0.05)
    if nargin < 4, q = 0.05; end
    assert(numel(x)==25, 'Expected 25 bins');
    assert(size(A,1)==25 && all(size(A)==size(B)), 'A/B must be 25xN and same size');

    % 1) p-values per bin (paired)
    p = nan(25,1);
    for i = 1:25
        ai = A(i,:); bi = B(i,:);
        ok = ~isnan(ai) & ~isnan(bi);
        if nnz(ok) >= 3
            [~, p(i)] = ttest(ai(ok), bi(ok));   % paired t-test
            % p(i) = signrank(ai(ok), bi(ok));   % nonparam paired alternative
        end
    end

    % 2) BH-FDR on 25 tests (ignore NaNs but still "bin-family" = 25 in spirit)
    sig = false(25,1);
    okp = ~isnan(p);
    if any(okp)
        sig(okp) = bh_fdr(p(okp), q);
    end

    % 3) put stars at top
    yl = ylim; yr = yl(2)-yl(1);
    yStar = yl(2) + 0.10*yr;
    ylim([yl(1), yl(2) + 0.18*yr]); % make room

    for i = 1:25
        if sig(i)
            text(x(i), yStar, '*', ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontSize',10,'FontWeight','bold', ...
                'Clipping','on');
        end
    end
end
