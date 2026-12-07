%% Choose matrices (NIST Matrix Market, Harwell-Boeing collection)
group = 'HB';
names = {'bcsstk03'};     % e.g. {'bcsstk03','can_445','jagmesh8'}
families = {};           % e.g. {'bcspwr','bcsstk','can','dwt','gre','fs','nos','jagmesh'}
                         % Set names = {} for family-only downloads.
showPlots = true;        % false: export PNG without displaying figures
showTable = true;        % only for small matrices, to avoid dense memory use
maxTableEntries = 1e6;

%% Optional Python batch invocation (normal interactive use is unchanged)
requestedName = strtrim(getenv('PERIODIC_MATRIX_NAME'));
calledFromPython = ~isempty(requestedName);
if calledFromPython
    names = {requestedName};
    families = {};
    showPlots = false;    % still save PNG; no interactive window in batch mode
    showTable = false;
end

%% Paths relative to this script (place it in scripts/)
scriptDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(scriptDir);
dataDir = fullfile(repoDir, 'data', 'raw', group);
imageDir = fullfile(repoDir, 'images', group);
if ~isfolder(dataDir), mkdir(dataDir); end
if ~isfolder(imageDir), mkdir(imageDir); end
options = weboptions('Timeout', 120);

%% Look up NIST file names and subcollections only when needed
names = cellfun(@canonicalName, names, 'UniformOutput', false);
families = cellfun(@canonicalName, families, 'UniformOutput', false);
needsCatalog = ~isempty(families) || any(cellfun(@(s) ...
    ~isfile(fullfile(dataDir, [s '.mtx'])), names));
sets = {}; originalNames = {}; catalogNames = {};
if needsCatalog
    catalogURL = 'https://math.nist.gov/MatrixMarket/matrices.html';
    fprintf('Reading NIST catalog...\n');
    html = webread(catalogURL, weboptions('Timeout', 120, 'ContentType', 'text'));
    links = regexp(html, 'Harwell-Boeing/([A-Za-z0-9_-]+)/([A-Za-z0-9_-]+)\.html', 'tokens', 'ignorecase');
    if isempty(links), error('No Harwell-Boeing entries found in the NIST catalog.'); end
    sets = cellfun(@(x) x{1}, links, 'UniformOutput', false);
    originalNames = cellfun(@(x) x{2}, links, 'UniformOutput', false);
    catalogNames = cellfun(@canonicalName, originalNames, 'UniformOutput', false);
    [~, keep] = unique(strcat(sets, '/', originalNames), 'stable');
    sets = sets(keep); originalNames = originalNames(keep); catalogNames = catalogNames(keep);
    for f = 1:numel(families)
        matching = startsWith(catalogNames, families{f});
        if ~any(matching), warning('No NIST matrices for family %s.', families{f}); end
        matchedNames = catalogNames(matching);
        names = [names(:); matchedNames(:)]; %#ok<AGROW>
    end
end
names = unique(names(:), 'stable');
if isempty(names), error('No matrices selected.'); end

%% Download, load, and plot
failed = {};
for k = 1:numel(names)
    name = names{k};
    filePath = fullfile(dataDir, [name '.mtx']);
    imagePath = fullfile(imageDir, [name '.png']);
    try
        if ~isfile(filePath)
            idx = find(strcmp(catalogNames, name));
            if numel(idx) ~= 1
                error('Expected one NIST match for %s; found %d.', name, numel(idx));
            end
            url = sprintf('https://math.nist.gov/pub/MatrixMarket2/Harwell-Boeing/%s/%s.mtx.gz', ...
                sets{idx}, originalNames{idx});
            fprintf('\nDownloading %s from %s\n', name, url);
            A = downloadMatrix(url, filePath, options);
        else
            fprintf('\nUsing existing file: %s\n', filePath);
            A = readSparseMTX(filePath);
        end
        fprintf('Matrix: %s/%s\n', group, name);
        fprintf('Size: %d rows x %d columns\n', size(A,1), size(A,2));
        fprintf('Nonzero entries: %d\n', nnz(A));
        fprintf('MTX saved at: %s\n', filePath);

        if showPlots, visibility = 'on'; else, visibility = 'off'; end
        figSpy = figure('Name', [group '/' name], 'Visible', visibility);
        spy(A);
        title([group '/' name], 'Interpreter', 'none');
        exportgraphics(figSpy, imagePath, 'Resolution', 300);
        fprintf('Sparsity plot saved to: %s\n', imagePath);
        if ~showPlots, close(figSpy); end

        if showTable && numel(names) == 1 && numel(A) <= maxTableEntries && isreal(A)
            fig = uifigure('Name', [group '/' name]);
            fig.Position = [100 100 740 490];
            uitable(fig, 'Data', full(A), 'Position', [20 20 700 450]);
        elseif showTable && numel(names) == 1
            fprintf('Dense table skipped (large or complex matrix).\n');
        end
    catch ME
        failed{end+1} = name; %#ok<SAGROW>
        warning('Failed for %s: %s', name, ME.message);
    end
end
fprintf('\nCompleted: %d/%d matrices.\n', numel(names)-numel(failed), numel(names));
if ~isempty(failed)
    fprintf('Failed: %s\n', strjoin(failed, ', '));
    if calledFromPython, error('NIST download or processing failed for %s.', requestedName); end
end

%% Local functions
function name = canonicalName(name)
    % NIST uses e.g. can__445 and fs__680_1; use SuiteSparse-style names locally.
    name = regexprep(lower(strtrim(char(name))), '_+', '_');
    name = regexprep(name, '\s+', '_');
    if isempty(regexp(name, '^[a-z0-9_]+$', 'once'))
        error('Invalid matrix/family name: %s', name);
    end
end

function A = downloadMatrix(url, destination, options)
    % Download to temporary directory; publish .mtx only after successful parsing.
    tmp = tempname;
    mkdir(tmp);
    cleanup = onCleanup(@() rmdir(tmp, 's')); %#ok<NASGU>
    gz = fullfile(tmp, 'matrix.mtx.gz');
    websave(gz, url, options);
    files = gunzip(gz, tmp);
    A = readSparseMTX(files{1});
    [ok, msg] = movefile(files{1}, destination);
    if ~ok, error('Could not save MTX: %s', msg); end
end

function A = readSparseMTX(filename)
    % Read sparse Matrix Market coordinate format without external dependencies.
    fid = fopen(filename, 'rt');
    if fid == -1, error('Cannot open %s.', filename); end
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
    line = fgetl(fid);
    if ~ischar(line), error('Empty MTX file.'); end
    header = strsplit(lower(strtrim(line)));
    if numel(header) ~= 5 || ~strcmp(header{1}, '%%matrixmarket') || ...
            ~strcmp(header{2}, 'matrix') || ~strcmp(header{3}, 'coordinate')
        error('Expected Matrix Market sparse coordinate format in %s.', filename);
    end
    field = header{4}; symmetry = header{5};
    switch field
        case 'pattern', fmt = '%f%f'; columns = 2;
        case {'real','integer'}, fmt = '%f%f%f'; columns = 3;
        case 'complex', fmt = '%f%f%f%f'; columns = 4;
        otherwise, error('Unsupported Matrix Market field: %s', field);
    end
    % Skip comments and blank lines before the size line.
    while true
        line = fgetl(fid);
        if ~ischar(line), error('Missing MTX dimensions.'); end
        line = strtrim(line);
        if ~isempty(line) && line(1) ~= '%', break; end
    end
    dims = sscanf(line, '%f');
    if numel(dims) ~= 3 || any(~isfinite(dims)) || any(dims < 0) || any(dims ~= fix(dims))
        error('Invalid Matrix Market dimensions.');
    end
    m = dims(1); n = dims(2); nz = dims(3);
    if nz == 0
        data = zeros(0, columns);
    else
        C = textscan(fid, fmt, 'CommentStyle', '%', 'CollectOutput', true, 'ReturnOnError', false);
        data = C{1};
        if size(data,1) ~= nz || size(data,2) ~= columns || any(~isfinite(data(:)))
            error('MTX entry count or values do not match header in %s.', filename);
        end
    end
    i = data(:,1); j = data(:,2);
    if any(i < 1 | i > m | i ~= fix(i) | j < 1 | j > n | j ~= fix(j))
        error('Invalid matrix coordinates in %s.', filename);
    end
    switch field
        case 'pattern', v = ones(nz,1);
        case 'complex', v = complex(data(:,3),data(:,4));
        otherwise, v = data(:,3);
    end
    if ~strcmp(symmetry,'general') && m ~= n
        error('Non-general Matrix Market matrix must be square.');
    end
    % Symmetric files store a single triangle. Reconstruct the other triangle.
    off = i ~= j;
    switch symmetry
        case 'general'
            A = sparse(i,j,v,m,n);
        case 'symmetric'
            A = sparse([i;j(off)],[j;i(off)],[v;v(off)],m,n);
        case 'skew-symmetric'
            A = sparse([i;j(off)],[j;i(off)],[v;-v(off)],m,n);
        case 'hermitian'
            A = sparse([i;j(off)],[j;i(off)],[v;conj(v(off))],m,n);
        otherwise
            error('Unsupported Matrix Market symmetry: %s', symmetry);
    end
end
