function compare_periodic_supports(outputPath, matrices)
%COMPARE_PERIODIC_SUPPORTS Reproduce the comparison on the bundled HB data.
%   COMPARE_PERIODIC_SUPPORTS('comparison.csv') writes one CSV row per
%   matrix, block size, direction, and cost setting. Use a new output path
%   when experimenting with the settings. By default, use every matrix and
%   block size in the existing HB block-size reports. An optional cell array
%   of matrix names runs a subset with the same settings.
    repo = fileparts(fileparts(mfilename('fullpath')));
    data = fullfile(repo, 'data', 'raw', 'HB');
    reports = fullfile(repo, 'results', 'HB');
    if nargin < 2
        files = dir(fullfile(reports, '*', 'block_sizes.csv'));
        matrices = cell(size(files));
        for k = 1:numel(files)
            [~, matrices{k}] = fileparts(files(k).folder);
        end
        matrices = sort(matrices);
    end
    directions = {'row','column','diagonal'};
    holeCost = 1;

    fid = fopen(outputPath, 'w');
    if fid < 0
        error('compare_periodic_supports:OpenFailed', 'Cannot open %s.', outputPath);
    end
    closeFile = onCleanup(@() fclose(fid));
    fprintf(fid, ['matrix,block_size,direction,point_cost,rule_cost,hole_cost,max_period,' ...
        'occupied_blocks,support_groups,repeated_groups,blocks_in_repeated_groups,' ...
        'largest_group_size,holes_rules,holes_exceptions,holes_covered,holes_residual,' ...
        'holes_cost,holes_largest_group_covered,exact_candidates,exact_rules,' ...
        'exact_covered,exact_residual,exact_cost,exact_largest_group_covered,' ...
        'holes_max_selected_period,exact_max_selected_period,' ...
        'holes_rules_above_12,exact_rules_above_12\n']);

    for idx = 1:numel(matrices)
        name = matrices{idx};
        mtx = fullfile(data, [name '.mtx']);
        if isfile(mtx)
            A = read_matrix_market(mtx);
        else
            A = load_matrix_with_fallback('HB', name, data);
        end
        legacy = csvread(fullfile(reports, name, 'block_sizes.csv'), 1, 0);
        for b = legacy(:,1).'
            % Use the common reference costs. Also probe the documented
            % size-6 repetition of bcsstk01 with a cheaper rule.
            ruleCosts = 5;
            if strcmp(name, 'bcsstk01') && b == 6, ruleCosts = [5 2]; end
            for ruleCost = ruleCosts
                options = {'PointCost',1, 'RuleCost',ruleCost};
                fprintf('%s, b=%d, rule cost=%d\n', name, b, ruleCost);
                holes = mine_periodic_supports_holes(A, b, options{:}, 'HoleCost',holeCost);
                exact = mine_periodic_supports_exact(A, b, options{:});
                sizes = arrayfun(@(g) size(g.positions,1), holes.groups);
                [largestSize, largestGroup] = max(sizes);
                for d = 1:numel(directions)
                    scan = directions{d};
                    h = periodic_scan_summary(holes.sequences, scan, largestGroup);
                    e = periodic_scan_summary(exact.sequences, scan, largestGroup);
                    assert(h.baseline == e.baseline && h.baseline == sum(sizes));
                    fprintf(fid, ['%s,%d,%s,%d,%d,%d,Inf,%d,%d,%d,%d,%d,' ...
                        '%d,%d,%d,%d,%g,%d,%d,%d,%d,%d,%g,%d,%d,%d,%d,%d\n'], ...
                        name,b,scan,1,ruleCost,holeCost,h.baseline, ...
                        numel(sizes),nnz(sizes > 1),sum(sizes(sizes > 1)),largestSize, ...
                        h.rules,h.holes,h.covered,h.residual,h.cost,h.largestCovered, ...
                        e.candidates,e.rules,e.covered,e.residual,e.cost,e.largestCovered, ...
                        h.maxPeriod,e.maxPeriod,h.rulesAbove12,e.rulesAbove12);
                end
            end
        end
    end
end
