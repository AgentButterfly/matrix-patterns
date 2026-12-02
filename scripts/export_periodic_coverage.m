function export_periodic_coverage(planPath, outputPrefix, stiffnessData)
%EXPORT_PERIODIC_COVERAGE Write direction summaries and selected rule coordinates.
%   PLANPATH is a CSV with columns batch,matrix,block_size,point_cost,
%   rule_cost,hole_cost,max_period. OUTPUTPREFIX prefixes two output CSVs.
%   STIFFNESSDATA is the directory for extra Matrix Market inputs.
    if nargin < 3, stiffnessData = ''; end
    reader = openFile(planPath, 'r');
    closeReader = onCleanup(@() fclose(reader));
    plan = textscan(reader, '%s%s%f%f%f%f%f', 'Delimiter', ',', 'HeaderLines', 1);
    summaryFile = openFile([outputPrefix '_summary.csv'], 'w');
    closeSummary = onCleanup(@() fclose(summaryFile));
    rulesFile = openFile([outputPrefix '_rules.csv'], 'w');
    closeRules = onCleanup(@() fclose(rulesFile));
    keyFields = ['batch,matrix,block_size,event_type,direction,method,' ...
        'point_cost,rule_cost,hole_cost,max_period'];
    fprintf(summaryFile, ['%s,grid_blocks,occupied_blocks,event_types_present,' ...
        'event_types_detected,selected_rules,distinct_periods,covered_blocks,' ...
        'residual_blocks,coverage_percent,representation_cost,lines_with_rules,' ...
        'hole_slots,max_selected_period\n'], keyFields);
    fprintf(rulesFile, ['%s,line,group_id,rule_index,period,first_t,last_t,span_slots,' ...
        'actual_occurrences,newly_covered,overlap_occurrences,hole_slots,group_size,' ...
        'event_occurrences_on_line,occupied_blocks_on_line,grid_slots_on_line,' ...
        'occupied_blocks_in_direction,matched_t,hole_t,matched_blocks,hole_blocks\n'], keyFields);

    repo = fileparts(fileparts(mfilename('fullpath')));
    for matrix = unique(plan{2}).'
        name = matrix{1};
        A = loadMatrix(repo, name, stiffnessData);
        matrixJobs = find(strcmp(plan{2}, name));
        for b = unique(plan{3}(matrixJobs)).'
            fprintf('%s b=%d\n', name, b);
            jobs = matrixJobs(plan{3}(matrixJobs) == b);
            for grouping = {'support','exact'}
                [groups, blocks, grid] = periodic_support_groups(A, b, grouping{1});
                groupSizes = arrayfun(@(g) size(g.positions,1), groups);
                for direction = 1:3
                    [events, occupied, lineOrigin] = scanEvents(blocks, grid, direction);
                    cuts = [0; find(any(diff(events(:,1:2),1,1) ~= 0,2)); size(events,1)];
                    for j = jobs.'
                        options = periodic_options('holes', false, 'PointCost', plan{4}(j), ...
                            'RuleCost', plan{5}(j), 'HoleCost', plan{6}(j), ...
                            'MaxPeriod', plan{7}(j));
                        key = {plan{1}{j},name,b,grouping{1},direction,options};
                        exportScan(events, cuts, occupied, lineOrigin, grid, ...
                            groupSizes, key, summaryFile, rulesFile);
                    end
                end
            end
        end
    end
end

function A = loadMatrix(repo, name, stiffnessData)
    raw = fullfile(repo, 'data', 'raw', 'HB');
    local = fullfile(raw,[name '.mtx']);
    external = fullfile(stiffnessData,[name '.mtx']);
    if isfile(local)
        A = read_matrix_market(local);
    elseif isfile(external)
        A = read_matrix_market(external);
    else
        A = load_matrix_with_fallback('HB', name, raw);
    end
end

function [events, occupied, origin] = scanEvents(blocks, grid, direction)
    group = blocks(:,1);
    i = blocks(:,2);
    j = blocks(:,3);
    origin = 1;
    switch direction
        case 1
            line = i;
            t = j;
            count = grid(1);
        case 2
            line = j;
            t = i;
            count = grid(2);
        case 3
            line = j-i;
            t = i;
            origin = 1-grid(1);
            count = sum(grid)-1;
    end
    events = sortrows([group line t]);
    occupied = accumarray(line-origin+1, 1, [count 1]);
end

function exportScan(events, cuts, occupied, origin, grid, sizes, key, summaryFile, rulesFile)
    [batch, matrix, b, grouping, direction, options] = key{:};
    names = {'row','column','diagonal'};
    methodNames = {'holes','exact_intervals'};
    solvers = {@solve_periodic_holes,@solve_periodic_exact};
    prefixes = cell(1,2);
    for method = 1:2
        prefixes{method} = sprintf('%s,%s,%d,%s,%s,%s,%.17g,%.17g,%.17g,%.17g', ...
            batch,matrix,b,grouping,names{direction},methodNames{method}, ...
            options.PointCost,options.RuleCost,options.HoleCost,options.MaxPeriod);
    end
    total = size(events,1);
    typeHits = false(numel(sizes),2);
    lineHits = false(numel(occupied),2);
    counts = zeros(2,4); % rules, unique coverage, holes and rule+exception cost
    periodHits = cell(1,2);

    % Without enough hits to pay for a rule the residual can never select one.
    candidates = find(diff(cuts) >= options.MinRepetitions & ...
        diff(cuts)*options.PointCost > options.RuleCost);
    for candidate = candidates.'
        first = cuts(candidate)+1;
        group = events(first,1);
        line = events(first,2);
        times = events(first:cuts(candidate+1),3);
        cap = min(options.MaxPeriod, floor((times(end)-times(1))/(options.MinRepetitions-1)));
        for method = 1:2
            result = solvers{method}(times, cap, options);
            if isempty(result.selected), continue; end
            lineId = line-origin+1;
            typeHits(group,method) = true;
            lineHits(lineId,method) = true;
            counts(method,:) = counts(method,:) + [numel(result.selected), result.coveredCount, ...
                sum(arrayfun(@(r) numel(r.holes),result.selected)), ...
                sum([result.selected.ruleCost])+sum([result.selected.exceptionCost])];
            for index = 1:numel(result.selected)
                rule = result.selected(index);
                periodHits{method}(rule.period) = true;
                writeRule(rulesFile, prefixes{method}, rule, line, group, index, ...
                    direction, sizes(group), numel(times), occupied(lineId), grid, total);
            end
        end
    end

    for method = 1:2
        residual = total-counts(method,2);
        pct = 0;
        if total > 0, pct = 100*counts(method,2)/total; end
        fprintf(summaryFile, '%s,%d,%d,%d,%d,%d,%d,%d,%d,%.8f,%.17g,%d,%d,%d\n', ...
            prefixes{method},prod(grid),total,numel(sizes),nnz(typeHits(:,method)), ...
            counts(method,1),nnz(periodHits{method}),counts(method,2),residual,pct, ...
            counts(method,4)+residual*options.PointCost,nnz(lineHits(:,method)), ...
            counts(method,3),numel(periodHits{method}));
    end
end

function writeRule(fid, prefix, rule, line, group, index, direction, groupSize, onLine, occupied, grid, total)
    switch direction
        case 1
            slots = grid(2);
        case 2
            slots = grid(1);
        case 3
            slots = min(grid(1),grid(2)-line)-max(1,1-line)+1;
    end
    holes = numel(rule.holes);
    actual = numel(rule.occurrences);
    fprintf(fid, '%s', prefix);
    fprintf(fid, ',%d', [line group index rule.period rule.first rule.last actual+holes ...
        actual numel(rule.newOccurrences) numel(rule.overlap) holes groupSize onLine occupied slots total]);
    fprintf(fid, ',%s,%s,%s,%s\n', strtrim(sprintf('%d ',rule.occurrences)), ...
        strtrim(sprintf('%d ',rule.holes)), encodeBlocks(rule.occurrences,direction,line), ...
        encodeBlocks(rule.holes,direction,line));
end

function formatted = encodeBlocks(times, direction, line)
    if isempty(times)
        formatted = '';
        return
    end
    switch direction
        case 1
            coordinates = [repmat(line,numel(times),1) times];
        case 2
            coordinates = [times repmat(line,numel(times),1)];
        case 3
            coordinates = [times times+line];
    end
    formatted = strtrim(sprintf('%d:%d ',coordinates.'));
end

function fid = openFile(path, mode)
    fid = fopen(path, mode);
    if fid < 0
        error('export_periodic_coverage:OpenFailed', 'Cannot open %s.', path);
    end
end
