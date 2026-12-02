function result = solve_periodic_holes(positions, maxPeriod, options)
%SOLVE_PERIODIC_HOLES Search each congruence class at each greedy iteration.
    [selected, record] = periodic_selection();
    residual = true(size(positions));
    minimum = options.MinRepetitions;
    pointCost = options.PointCost;
    holeCost = options.HoleCost;
    if isnumeric(options.RuleCost)
        % A constant rule cost gives a lower bound on the number of hits
        % needed to pay for a rule. Equality is left in the search.
        minimum = max(minimum, ceil(options.RuleCost / pointCost));
        if numel(positions) >= minimum
            maxPeriod = min(maxPeriod, floor((positions(end)-positions(1))/(minimum-1)));
        end
    end
    classes = struct('period',{},'indices',{},'holePrefix',{},'ruleCost',{});
    if numel(positions) >= minimum
        periods = 1:maxPeriod;
        if strcmp(options.PeriodStrategy, 'pair_differences')
            periods = periodic_pair_periods(positions, maxPeriod);
        end
        byPeriod = cell(numel(periods),1);
        indices = (1:numel(positions)).';
        for k = 1:numel(periods)
            period = periods(k);
            sorted = sortrows([mod(positions, period), indices]);
            cuts = [0; find(diff(sorted(:,1))); numel(positions)];
            eligible = find(diff(cuts) >= minimum);
            if isempty(eligible), continue; end
            ruleCost = options.RuleCost;
            if isa(ruleCost, 'function_handle')
                ruleCost = ruleCost(period);
                validateattributes(ruleCost, {'numeric'}, {'scalar','real','finite','nonnegative'});
                ruleCost = double(ruleCost);
            end
            groups = mat2cell(sorted(:,2), diff(cuts), 1);
            groups = groups(eligible);
            prefixes = cellfun(@(ids) holePrefix(positions(ids),period), ...
                groups, 'UniformOutput',false);
            byPeriod{k} = struct('period',period,'indices',groups, ...
                'holePrefix',prefixes,'ruleCost',ruleCost);
        end
        nonempty = ~cellfun(@isempty,byPeriod);
        if any(nonempty)
            classes = vertcat(byPeriod{nonempty});
        end
    end

    while nnz(residual) >= 1
        bestGain = 0;
        for c = 1:numel(classes)
            cls = classes(c);
            uncovered = residual(cls.indices);
            if pointCost*nnz(uncovered)-cls.ruleCost <= bestGain, continue; end
            [gain, first, last] = bestInterval(uncovered, ...
                cls.holePrefix, minimum, pointCost, holeCost, cls.ruleCost);
            if gain > bestGain
                bestGain = gain;
                best = cls;
                bestRange = [first last];
            end
        end
        if bestGain <= 0, break; end

        indices = best.indices(bestRange(1):bestRange(2));
        item = record;
        item.period = best.period;
        item.occurrences = positions(indices);
        item.repetitions = numel(indices);
        item.first = item.occurrences(1);
        item.last = item.occurrences(end);
        item.residue = mod(item.first, item.period);
        item.holes = setdiff((item.first:item.period:item.last).', item.occurrences);
        item.newOccurrences = positions(indices(residual(indices)));
        item.overlap = positions(indices(~residual(indices)));
        item.ruleCost = best.ruleCost;
        item.exceptionCost = holeCost * numel(item.holes);
        item.gain = bestGain;
        selected(end+1,1) = item; %#ok<AGROW>
        residual(indices) = false;
    end
    result = periodic_selection(positions, residual, selected, pointCost);
end

function prefix = holePrefix(times, period)
    % Hole count between occurrences i and j is prefix(j)-prefix(i).
    prefix = (times - times(1)) / period - (0:numel(times)-1).';
end

function [gain, first, last] = bestInterval(uncovered, holes, minimum, pointCost, holeCost, ruleCost)
    points = [0; cumsum(uncovered)] * pointCost;
    holeCosts = holeCost * holes;
    leftCosts = points(1:end-1) - holeCosts;
    rightGains = points(2:end) - holeCosts;
    % For right end j, eligible left ends are 1 .. j-minimum+1.
    % Maintain the cheapest eligible left end, preferring the first on ties.
    [prefixMin, prefixes] = cummin(leftCosts(1:end-minimum+1));
    [gain, idx] = max(rightGains(minimum:end) - prefixMin - ruleCost);
    first = prefixes(idx);
    last = idx + minimum - 1;
end
