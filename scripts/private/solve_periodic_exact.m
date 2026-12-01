function result = solve_periodic_exact(positions, maxPeriod, options)
%SOLVE_PERIODIC_EXACT Generate maximal exact runs before greedy selection.
    [selected, record] = periodic_selection();
    residual = true(size(positions));
    % Each row holds period, residue, first, last and repetition count.
    runs = findRuns(positions, maxPeriod, options.MinRepetitions);
    candidates = struct('period',num2cell(runs(:,1)), 'residue',num2cell(runs(:,2)), ...
        'first',num2cell(runs(:,3)), 'last',num2cell(runs(:,4)), ...
        'repetitions',num2cell(runs(:,5)), 'ruleCost',[]);
    if ~isempty(candidates)
        costs = options.RuleCost;
        if isa(costs, 'function_handle')
            costs = arrayfun(@(item) candidateCost(item, options.RuleCost), candidates);
        else
            costs = repmat(costs, numel(candidates), 1);
        end
        costCells = num2cell(costs);
        [candidates.ruleCost] = costCells{:};
        active = find(options.PointCost * runs(:,5) > costs);
        if ~isempty(active)
            % Sparse incidence lets one product count all marginal covers.
            membership = candidateMembership(runs(active,:), positions);
            while any(residual)
                gains = options.PointCost * (membership.' * double(residual)) - costs(active);
                [gain, k] = max(gains);
                if gain <= 0, break; end
                interval = candidates(active(k));
                indices = find(membership(:,k));
                item = record;
                item.period = interval.period;
                item.residue = interval.residue;
                item.first = interval.first;
                item.last = interval.last;
                item.repetitions = interval.repetitions;
                item.occurrences = positions(indices);
                item.newOccurrences = positions(indices(residual(indices)));
                item.overlap = positions(indices(~residual(indices)));
                item.ruleCost = interval.ruleCost;
                item.gain = gain;
                selected(end+1,1) = item; %#ok<AGROW>
                residual(indices) = false;
            end
        end
    end
    result = periodic_selection(positions, residual, selected, options.PointCost);
    result.candidates = candidates;
end

function runs = findRuns(positions, maxPeriod, minimum)
    runs = zeros(0,5);
    if numel(positions) < minimum, return; end
    periods = periodic_pair_periods(positions, maxPeriod);
    if isempty(periods), return; end
    byPeriod = cell(numel(periods),1);
    indices = (1:numel(positions)).';
    for k = 1:numel(periods)
        period = periods(k);
        sorted = sortrows([mod(positions, period), indices]);
        times = positions(sorted(:,2));
        breaks = diff(sorted(:,1)) ~= 0 | diff(times) ~= period;
        cuts = [0; find(breaks); numel(positions)];
        counts = diff(cuts);
        eligible = find(counts >= minimum);
        starts = cuts(eligible)+1;
        byPeriod{k} = [repmat(period,numel(starts),1), sorted(starts,1), ...
            times(starts), times(cuts(eligible+1)), counts(eligible)];
    end
    runs = vertcat(byPeriod{:});
end

function cost = candidateCost(candidate, ruleCost)
    cost = ruleCost(candidate);
    validateattributes(cost, {'numeric'}, {'scalar','real','finite','nonnegative'});
    cost = double(cost);
end

function membership = candidateMembership(runs, positions)
    counts = runs(:,5);
    ids = repelem((1:size(runs,1)).', counts);
    starts = repelem(cumsum(counts)-counts+1, counts);
    ids = ids(:);
    offsets = (1:sum(counts)).' - starts(:);
    slots = runs(ids,3) + runs(ids,1).*offsets;
    [~, indices] = ismember(slots, positions);
    membership = sparse(indices, ids, 1, numel(positions), size(runs,1));
end
