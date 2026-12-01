function compare_bcs_block_groupings(screeningPath, periodicPath, stiffnessData, matrices)
%COMPARE_BCS_BLOCK_GROUPINGS Screen the additional BCS/HB matrices.
%   Write the existing upper-triangle metrics and a full-grid comparison of
%   support and exact block equality in all scans. STIFFNESSDATA is the
%   directory containing bcsstk02, bcsstk17 and bcsstk18 as Matrix Market
%   files. Omit it to run only the four bundled mass matrices. MATRICES
%   optionally selects a subset by name.
    repo = fileparts(fileparts(mfilename('fullpath')));
    data = fullfile(repo, 'data', 'raw', 'HB');
    if nargin < 3, stiffnessData = ''; end
    if nargin < 4
        matrices = {'bcsstm01','bcsstm02','bcsstm03','bcsstm22'};
        if ~isempty(stiffnessData)
            matrices = [{'bcsstk02','bcsstk17','bcsstk18'}, matrices];
        end
    end
    maxPeriod = previousMaxPeriod(fullfile(repo, 'results', 'periodic_supports_comparison.csv'));
    screening = openOutput(screeningPath);
    closeScreening = onCleanup(@() fclose(screening));
    periodic = openOutput(periodicPath);
    closePeriodic = onCleanup(@() fclose(periodic));
    fprintf(periodic, ['matrix,block_size,grouping,direction,point_cost,rule_cost,hole_cost,' ...
        'max_period,occupied_blocks,groups,repeated_groups,blocks_in_repeated_groups,' ...
        'largest_group_size,holes_rules,holes_exceptions,holes_covered,holes_residual,' ...
        'holes_cost,holes_largest_group_covered,holes_max_selected_period,' ...
        'exact_candidates,exact_rules,exact_covered,exact_residual,exact_cost,' ...
        'exact_largest_group_covered,exact_max_selected_period\n']);

    for i = 1:numel(matrices)
        name = matrices{i};
        if startsWith(name,'bcsstk')
            A = read_matrix_market(fullfile(stiffnessData,[name '.mtx']));
        else
            A = load_matrix_with_fallback('HB', name, data);
        end
        blockSizes = [1 2 3 4 6 8 12 14 16 20 24 32];
        if size(A,1) > 10000
            blockSizes = [8 12 16 24 32 48 64 96];
        end
        fprintf('Screening %s, sizes %s\n', name, mat2str(blockSizes));
        [summary, analysis] = compare_block_sizes(A, blockSizes);
        supportLargest = cellfun(@(r) largestGroup(r.supportGroups), analysis);
        exactLargest = cellfun(@(r) largestGroup(r.equalGroups), analysis);
        selected = selectSizes(summary, supportLargest, exactLargest);
        writeScreening(screening, name, summary, supportLargest, exactLargest, selected, i == 1);
        fprintf('%s selected blocks %s, maximum period %d\n', name, mat2str(selected), maxPeriod);
        for b = selected
            for grouping = {'support','exact'}
                for ruleCost = [5 2]
                    options = {'Grouping',grouping{1}, 'MaxPeriod',maxPeriod, 'RuleCost',ruleCost};
                    holes = mine_periodic_supports_holes(A, b, options{:});
                    exact = mine_periodic_supports_exact(A, b, options{:});
                    writeScans(periodic, name, b, grouping{1}, ruleCost, maxPeriod, holes, exact);
                end
            end
        end
    end
end

function selected = selectSizes(summary, supportLargest, exactLargest)
    sizes = summary.BlockSize;
    blocked = find(sizes > 1);
    selected = sizes(1); % Finest screened decomposition.
    for repeated = {summary.BlocksInRepeatedSupports, summary.BlocksInExactRepeats}
        counts = repeated{1};
        ranked = sortrows([-counts(blocked), sizes(blocked)]);
        nonzero = ranked(ranked(:,1) < 0,2);
        selected = [selected nonzero(1:min(2,end)).']; %#ok<AGROW>
    end
    for largest = {supportLargest, exactLargest}
        eligible = sizes(largest{1} >= 3 & sizes > 1);
        if ~isempty(eligible), selected(end+1) = max(eligible); end %#ok<AGROW>
    end
    selected = unique(selected);
end

function count = largestGroup(groups)
    count = max([0 groups.count]);
end

function writeScreening(fid, matrixName, result, supportLargest, exactLargest, selected, header)
    names = result.Properties.VariableNames;
    if header
        fprintf(fid, 'matrix,%s,LargestRepeatedSupport,LargestRepeatedExact,SelectedForMining\n', strjoin(names,','));
    end
    values = zeros(numel(result.BlockSize),numel(names));
    for k = 1:numel(names)
        values(:,k) = double(result.(names{k}));
    end
    for k = 1:size(values,1)
        fprintf(fid, '%s', matrixName);
        fprintf(fid, ',%d', [values(k,:) supportLargest(k) exactLargest(k) ismember(result.BlockSize(k),selected)]);
        fprintf(fid, '\n');
    end
end

function writeScans(fid, name, b, grouping, ruleCost, maxPeriod, holes, exact)
    sizes = arrayfun(@(g) size(g.positions,1), holes.groups);
    [largestSize, largestId] = max(sizes);
    assert(isequal(holes.groups, exact.groups));
    for direction = {'row','column','diagonal'}
        scan = direction{1};
        h = periodic_scan_summary(holes.sequences, scan, largestId);
        e = periodic_scan_summary(exact.sequences, scan, largestId);
        assert(h.baseline == e.baseline && h.baseline == sum(sizes));
        assert(h.maxPeriod <= maxPeriod && e.maxPeriod <= maxPeriod);
        fprintf(fid, '%s,%d,%s,%s', name,b,grouping,scan);
        fprintf(fid, ',%d', [1 ruleCost 1 maxPeriod h.baseline numel(sizes) ...
            nnz(sizes > 1) sum(sizes(sizes > 1)) largestSize ...
            h.rules h.holes h.covered h.residual h.cost h.largestCovered h.maxPeriod ...
            e.candidates e.rules e.covered e.residual e.cost e.largestCovered e.maxPeriod]);
        fprintf(fid, '\n');
    end
end

function maxPeriod = previousMaxPeriod(path)
    fid = fopen(path, 'r');
    if fid < 0
        error('compare_bcs_block_groupings:OpenFailed', 'Cannot read %s.', path);
    end
    closeFile = onCleanup(@() fclose(fid));
    names = strsplit(fgetl(fid), ',');
    selected = ismember(names, {'holes_max_selected_period','exact_max_selected_period'});
    if nnz(selected) ~= 2
        error('compare_bcs_block_groupings:MissingPeriods', 'Prior report is missing selected periods.');
    end
    format = repmat({'%*s'},size(names));
    format(selected) = {'%f'};
    periods = textscan(fid, strjoin(format,''), 'Delimiter',',');
    maxPeriod = max(vertcat(periods{:}));
    validateattributes(maxPeriod, {'numeric'}, {'scalar','finite','positive','integer'});
end

function fid = openOutput(path)
    fid = fopen(path, 'w');
    if fid < 0
        error('compare_bcs_block_groupings:OpenFailed', 'Cannot write %s.', path);
    end
end
