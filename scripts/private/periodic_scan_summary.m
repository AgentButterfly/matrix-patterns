function stats = periodic_scan_summary(sequences, direction, largestGroup)
    sequences = sequences(strcmp({sequences.direction},direction));
    stats = struct('baseline',0,'rules',0,'holes',0,'covered',0, ...
        'residual',0,'cost',0,'largestCovered',0,'candidates',0, ...
        'maxPeriod',0,'rulesAbove12',0);
    for k = 1:numel(sequences)
        s = sequences(k).selection;
        stats.baseline = stats.baseline + s.initialCost;
        stats.rules = stats.rules + numel(s.selected);
        periods = [s.selected.period];
        stats.maxPeriod = max([stats.maxPeriod periods]);
        stats.rulesAbove12 = stats.rulesAbove12 + nnz(periods > 12);
        stats.holes = stats.holes + sum(arrayfun(@(r) numel(r.holes),s.selected));
        stats.covered = stats.covered + s.coveredCount;
        stats.residual = stats.residual + numel(s.residual);
        stats.cost = stats.cost + s.finalCost;
        if sequences(k).group == largestGroup
            stats.largestCovered = stats.largestCovered + s.coveredCount;
        end
        if isfield(s,'candidates')
            stats.candidates = stats.candidates + numel(s.candidates);
        end
    end
    assert(stats.covered + stats.residual == stats.baseline);
end
