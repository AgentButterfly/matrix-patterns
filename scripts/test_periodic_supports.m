function test_periodic_supports()
%TEST_PERIODIC_SUPPORTS Exercise detection, coverage, costs and scan mapping.
    T = setdiff(1:103, [21 42 63]);
    holes = greedy_periodic_with_holes(T, [1 103], 'MaxPeriod', 1);
    exact = greedy_periodic_exact(T, [1 103], 'MaxPeriod', 1);
    assert(holes.coveredCount == 100 && holes.finalCost == 8 && holes.totalGain == 92);
    assert(numel(holes.selected) == 1 && holes.selected.period == 1);
    assert(isequal(holes.selected.holes, [21;42;63]));
    assert(exact.coveredCount == 100 && exact.finalCost == 20 && numel(exact.selected) == 4);
    expensive = greedy_periodic_with_holes(T, [1 103], 'MaxPeriod', 1, 'HoleCost', 100);
    assert(expensive.finalCost == 20 && isempty(vertcat(expensive.selected.holes)));

    T = [1 5 11];
    options = {'MaxPeriod',2,'RuleCost',0.5,'HoleCost',0.125};
    exhaustive = greedy_periodic_with_holes(T, [1 11], options{:});
    heuristic = greedy_periodic_with_holes(T, [1 11], options{:}, 'PeriodStrategy','pair_differences');
    assert(exhaustive.selected.period == 2 && exhaustive.coveredCount == 3);
    assert(isempty(heuristic.selected) && isequal(heuristic.residual,T.'));
    exact = greedy_periodic_exact([1 3 5 7 11 13 15 17 20 22 24], [1 24], ...
        'MaxPeriod',2, 'RuleCost',@(run) 2 + (run.repetitions == 3));
    runs = exact.candidates([exact.candidates.period] == 2);
    assert(isequal([runs.first; runs.last; runs.residue], [20 1 11; 24 7 17; 0 1 1]));
    assert(numel(exact.selected) == 2 && isequal(exact.residual,[20;22;24]));

    T = [1 2 3 4 5 8 11 14];
    exact = greedy_periodic_exact(T, [1 14], 'RuleCost',2, 'MaxPeriod',3);
    holes = greedy_periodic_with_holes(T, [1 14], 'RuleCost',@(p) 2+0*p, ...
        'HoleCost',100, 'MaxPeriod',3);
    for result = {exact, holes}
        r = result{1};
        assert(isequal([r.selected.period],[1 3]));
        assert(isequal(r.selected(2).overlap,[2;5]));
        assert(isequal(r.selected(2).newOccurrences,[8;11;14]));
        assert(r.coveredCount == 8 && r.finalCost == 4 && r.totalGain == 4);
    end

    for solver = {@greedy_periodic_exact, @greedy_periodic_with_holes}
        r = solver{1}([], [1 4]);
        assert(r.coveredCount == 0 && r.finalCost == 0 && isempty(r.selected));
        r = solver{1}(1:3, [1 10], 'RuleCost',3);
        assert(isempty(r.selected) && r.finalCost == 3);
        r = solver{1}([7 1 4 4], [1 20], 'MaxPeriod',3, 'RuleCost',1);
        assert(r.coveredCount == 3 && r.selected.period == 3);
    end

    T = 1:17:86;
    for solver = {@greedy_periodic_exact, @greedy_periodic_with_holes}
        r = solver{1}(T, [1 86], 'RuleCost',2);
        assert(numel(r.selected) == 1 && r.selected.period == 17 && r.coveredCount == 6);
    end
    r = greedy_periodic_with_holes([1 18 35 69 86 103], [1 103], 'RuleCost',4);
    assert(r.selected.period == 17 && isequal(r.selected.holes,52) && r.totalGain == 1);

    testHolesAgainstEnumeration();
    testExactAgainstEnumeration();
    testMatrixScans();
    testExactGrouping();
    fprintf('All periodic support tests passed.\n');
end

function testHolesAgainstEnumeration()
    % Check the maximum marginal gain at every step against all endpoints.
    % Integer and exactly representable fractional costs avoid roundoff ties.
    for mask = 0:255
        T = find(bitget(uint16(mask), 1:8)).';
        holeCost = mod(mask,4) / 2;
        minReps = 2 + mod(mask,3);
        maxPeriod = 4;
        ruleCost = @(p) p / 4;
        result = greedy_periodic_with_holes(T, [1 8], 'PointCost',1.5, ...
            'RuleCost',ruleCost,'HoleCost',holeCost,'MinRepetitions',minReps, ...
            'MaxPeriod',maxPeriod);
        residual = T;
        for k = 1:numel(result.selected)
            rule = result.selected(k);
            expected = bestGain(T, residual, holeCost, ruleCost, maxPeriod, minReps);
            assert(rule.gain == expected);
            actual = intersect((rule.first:rule.period:rule.last).', T);
            assert(isequal(rule.occurrences, actual));
            assert(isequal(rule.newOccurrences, intersect(actual,residual)));
            assert(isequal(rule.overlap, setdiff(actual,residual)));
            residual = setdiff(residual, actual);
        end
        assert(bestGain(T, residual, holeCost, ruleCost, maxPeriod, minReps) <= 0);
        assert(isequal(result.residual,residual(:)));
        assert(result.totalGain == sum([result.selected.gain]));
    end
end

function gain = bestGain(T, residual, holeCost, ruleCost, maxPeriod, minReps)
    gain = 0;
    for p = 1:maxPeriod
        for i = 1:numel(T)
            for j = i:numel(T)
                if mod(T(j)-T(i),p) ~= 0, continue; end
                slots = T(i):p:T(j);
                count = nnz(ismember(slots,T));
                if count < minReps, continue; end
                newlyCovered = nnz(ismember(slots,residual));
                gain = max(gain, 1.5*newlyCovered - holeCost*(numel(slots)-count) - ruleCost(p));
            end
        end
    end
end

function testExactAgainstEnumeration()
    for mask = 0:127
        T = find(bitget(uint16(mask),1:7));
        T = T(:);
        result = greedy_periodic_exact(T, [1 7], 'MaxPeriod',3, 'RuleCost',2);
        expected = zeros(0,3);
        for p = 1:3
            for t = T.'
                if any(T == t-p), continue; end
                last = t;
                while any(T == last+p), last = last+p; end
                if last-t >= 2*p
                    expected(end+1,:) = [p t last]; %#ok<AGROW>
                end
            end
        end
        actual = reshape([result.candidates.period; result.candidates.first; ...
            result.candidates.last], 3, []).';
        assert(isequal(sortrows(actual),sortrows(expected)));
        residual = T;
        for k = 1:numel(result.selected)
            gains = candidateGains(expected, residual);
            rule = result.selected(k);
            assert(rule.gain == max(gains));
            residual = setdiff(residual, rule.occurrences);
        end
        assert(all(candidateGains(expected, residual) <= 0));
        assert(isequal(result.residual,residual));
        assert(result.totalGain == sum([result.selected.gain]));
    end
end

function gains = candidateGains(candidates, residual)
    gains = zeros(size(candidates,1),1);
    for k = 1:numel(gains)
        p = candidates(k,1);
        slots = candidates(k,2):p:candidates(k,3);
        gains(k) = nnz(ismember(slots,residual))-2;
    end
end

function testMatrixScans()
    % One bitmap planted in a row, column, and both signed diagonal offsets.
    blocks = [2 1;2 3;2 5;1 8;3 8;5 8;1 3;3 5;5 7;3 1;4 2;5 3];
    rows = 2*blocks(:,1)-1;
    cols = 2*blocks(:,2)-1;
    A = sparse([rows;rows+1;2;13;1], [cols;cols+1;13;1;17], ...
        [(1:2*size(blocks,1)).';1i;2;3], 13, 17);
    cases = {'row',2,[1 9],[2 1;2 3;2 5]; ...
             'column',8,[1 7],[1 8;3 8;5 8]; ...
             'diagonal',2,[1 7],[1 3;3 5;5 7]; ...
             'diagonal',-2,[3 7],[3 1;4 2;5 3]};
    for solver = {@mine_periodic_supports_exact, @mine_periodic_supports_holes}
        report = solver{1}(A, 2, 'RuleCost',2, 'MaxPeriod',3);
        assert(isequal(report.blockGridSize,[7 9]) && numel(report.groups) == 4);
        group = find(arrayfun(@(g) size(g.positions,1) == size(blocks,1), report.groups));
        assert(isequal(report.groups(group).bitmap, logical(speye(2))));
        assert(isequal(sortrows(report.groups(group).positions), sortrows(blocks)));
        assert(ismember([1 2],vertcat(report.groups.shape),'rows'));
        assert(ismember([2 1],vertcat(report.groups.shape),'rows'));
        for k = 1:size(cases,1)
            sequences = report.sequences;
            idx = [sequences.group] == group & strcmp({sequences.direction},cases{k,1}) ...
                & [sequences.line] == cases{k,2};
            seq = sequences(idx);
            assert(isscalar(seq) && isequal(seq.bounds,cases{k,3}));
            assert(isequal(seq.selection.selected.blockCoordinates,cases{k,4}));
        end
        empty = solver{1}(sparse(3,5), 2);
        assert(isempty(empty.groups) && isempty(empty.sequences));
        vector = solver{1}(sparse([1 2 3 4]), 1, 'RuleCost',2);
        assert(numel(vector.groups) == 1 && size(vector.groups.positions,1) == 4);
    end

    % A position occupied by another support is a hole for the target group.
    A = sparse([1 1 2 1], [1 3 6 7], [1 2 3 4], 2, 8);
    report = mine_periodic_supports_holes(A, 2, 'RuleCost',1, 'HoleCost',0.5, 'MaxPeriod',1);
    seq = report.sequences(strcmp({report.sequences.direction},'row'));
    idx = arrayfun(@(s) numel(s.positions) == 3,seq);
    assert(isequal(seq(idx).selection.selected.holeCoordinates, [1 3]));
end

function testExactGrouping()
    % All six blocks have the same support, with alternating coefficients.
    A = spdiags(repelem([1;2;1;2;1;2], 2), 0, 12, 12);
    for solver = {@mine_periodic_supports_exact, @mine_periodic_supports_holes}
        support = solver{1}(A, 2, 'RuleCost',2);
        equal = solver{1}(A, 2, 'RuleCost',2, 'Grouping','exact');
        assert(strcmp(support.grouping,'support') && numel(support.groups) == 1);
        assert(strcmp(equal.grouping,'exact') && numel(equal.groups) == 2);
        supportDiag = support.sequences(strcmp({support.sequences.direction},'diagonal'));
        equalDiag = equal.sequences(strcmp({equal.sequences.direction},'diagonal'));
        assert(supportDiag.selection.selected.period == 1);
        assert(all(arrayfun(@(s) s.selection.selected.period == 2, equalDiag)));
        assert(isequal(sortrows(vertcat(equal.groups.positions)),support.groups.positions));
        for g = equal.groups.'
            assert(isequal(g.bitmap, support.groups.bitmap));
            assert(all(mod(g.positions(:,1),2) == mod(g.positions(1,1),2)));
        end
    end

    A = spdiags([1;1;1+eps;1], 0, 4, 4);
    equal = mine_periodic_supports_exact(A, 2, 'Grouping','exact');
    assert(numel(equal.groups) == 2);
end
