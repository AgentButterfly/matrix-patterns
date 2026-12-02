function report = mine_periodic_supports(A, b, options, solve)
%MINE_PERIODIC_SUPPORTS Build independent 1-based scans for each support.
    [groups, blockGroups, gridSize] = periodic_support_groups(A, b, options.Grouping);
    scans = {'row','column','diagonal'};
    results = struct('group',{},'direction',{},'line',{},'bounds',{}, ...
        'positions',{},'blockCoordinates',{},'selection',{});
    if ~isempty(blockGroups)
        g = blockGroups(:,1);
        i = blockGroups(:,2);
        j = blockGroups(:,3);
        indices = {[g i j], [g j i], [g j-i i]};
        for direction = 1:numel(scans)
            events = sortrows(indices{direction});
            cuts = [0; find(any(diff(events(:,1:2),1,1) ~= 0,2)); size(events,1)];
            start = numel(results);
            for k = numel(cuts)-1:-1:1
                first = cuts(k)+1;
                group = events(first,1);
                line = events(first,2);
                positions = events(first:cuts(k+1),3);
                switch direction
                    case 1
                        bounds = [1 gridSize(2)];
                    case 2
                        bounds = [1 gridSize(1)];
                    case 3
                        bounds = [max(1,1-line), min(gridSize(1),gridSize(2)-line)];
                end
                maxPeriod = min(double(options.MaxPeriod), ...
                    floor((positions(end)-positions(1))/(options.MinRepetitions-1)));
                selection = solve(positions, maxPeriod, options);
                for s = 1:numel(selection.selected)
                    rule = selection.selected(s);
                    selection.selected(s).blockCoordinates = coordinates(rule.occurrences, direction, line);
                    selection.selected(s).holeCoordinates = coordinates(rule.holes, direction, line);
                end
                selection.residualCoordinates = coordinates(selection.residual, direction, line);
                results(start+k,1) = struct('group',group,'direction',scans{direction}, ...
                    'line',line,'bounds',bounds,'positions',positions, ...
                    'blockCoordinates',coordinates(positions,direction,line),'selection',selection);
            end
        end
    end
    report = struct('blockSize',double(b),'blockGridSize',gridSize, ...
        'grouping',char(options.Grouping),'groups',groups,'sequences',results);
end

function ij = coordinates(positions, direction, line)
    switch direction
        case 1
            ij = [repmat(line,numel(positions),1), positions];
        case 2
            ij = [positions, repmat(line,numel(positions),1)];
        case 3
            ij = [positions, positions+line];
    end
end
