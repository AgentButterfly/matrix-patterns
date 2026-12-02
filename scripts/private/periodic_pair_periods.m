function periods = periodic_pair_periods(positions, maxPeriod)
%PERIODIC_PAIR_PERIODS Positive pair differences, limited to maxPeriod.
    if maxPeriod <= 1e6
        found = false(maxPeriod, 1);
    else
        found = sparse(maxPeriod, 1);
    end
    last = 1;
    for first = 1:numel(positions)-1
        last = max(last, first);
        while last < numel(positions) && positions(last+1)-positions(first) <= maxPeriod
            last = last + 1;
        end
        found(positions(first+1:last) - positions(first)) = true;
    end
    periods = find(found).';
end
