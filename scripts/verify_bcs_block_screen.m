function verify_bcs_block_screen(name, b, stiffnessData, screenPath)
%VERIFY_BCS_BLOCK_SCREEN Compare one large-matrix audit row with the legacy screen.
%   NAME and B select a stiffness matrix and block size from SCREENPATH.
%   STIFFNESSDATA contains the source Matrix Market file.
    fid = fopen(screenPath, 'r');
    if fid < 0
        error('verify_bcs_block_screen:OpenFailed', 'Cannot open %s.', screenPath);
    end
    closeFile = onCleanup(@() fclose(fid));
    fields = strsplit(fgetl(fid), ',');
    columns = textscan(fid, ['%s' repmat('%f',1,numel(fields)-1)], 'Delimiter', ',');
    row = strcmp(columns{1},name) & columns{2} == b;
    if nnz(row) ~= 1
        error('verify_bcs_block_screen:MissingRow', 'Expected one row for %s at size %d.', name, b);
    end

    A = read_matrix_market(fullfile(stiffnessData,[name '.mtx']));
    [summary, analysis] = compare_block_sizes(A,b);
    names = summary.Properties.VariableNames;
    values = zeros(1,numel(names));
    for k = 1:numel(names)
        values(k) = double(summary.(names{k}));
    end
    report = analysis{1};
    values = [values max([0 report.supportGroups.count]) max([0 report.equalGroups.count])];
    expected = cellfun(@(x) x(row), columns(2:end-1));
    assert(isequal(values,expected), 'Legacy and independent screening counts differ.');
    fprintf('Legacy screen matches %s at size %d.\n', name, b);
end
