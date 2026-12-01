function [groups, blockGroups, gridSize] = periodic_support_groups(A, b, grouping)
%PERIODIC_SUPPORT_GROUPS Group blocks by shape, support and optional values.
    if ~(isnumeric(A) || islogical(A)) || ~ismatrix(A)
        error('periodic_supports:InvalidMatrix', 'A must be a numeric or logical matrix.');
    end
    validateattributes(b, {'numeric'}, {'scalar','real','finite','positive','integer'});
    b = double(b);
    matrixSize = size(A);
    gridSize = ceil(matrixSize / b);
    groups = struct('shape',{},'bitmap',{},'positions',{});
    blockGroups = zeros(0,3);
    useValues = strcmp(grouping, 'exact');
    if useValues
        [rows, cols, values] = find(A);
    else
        [rows, cols] = find(A);
    end
    if isempty(rows), return; end
    rows = rows(:);
    cols = cols(:);

    blockRows = floor((rows-1)/b)+1;
    blockCols = floor((cols-1)/b)+1;
    localRows = mod(rows-1,b)+1;
    localCols = mod(cols-1,b)+1;
    [entries, order] = sortrows([blockRows, blockCols, localRows, localCols]);
    if useValues
        values = values(order);
        valueBytes = coefficientBytes(real(values));
        if ~isreal(values)
            valueBytes = [valueBytes; coefficientBytes(imag(values))];
        end
    end
    cuts = [0; find(any(diff(entries(:,1:2),1,1) ~= 0,2)); numel(rows)];
    count = numel(cuts)-1;
    keys = cell(count,1);
    shapes = zeros(count,2);
    blockPositions = entries(cuts(1:end-1)+1,1:2);
    for k = 1:count
        range = cuts(k)+1:cuts(k+1);
        local = entries(range,3:4);
        shapes(k,:) = min(b, matrixSize - (blockPositions(k,:)-1)*b);
        % Canonical row-major indices encode the set bits without padding.
        bits = (local(:,1)-1)*shapes(k,2) + local(:,2);
        keys{k} = sprintf('%d,', [shapes(k,:) bits.']);
        if useValues
            keys{k} = [keys{k} 'V' sprintf('%02x', valueBytes(:,range))];
        end
    end
    [~, representatives, groupIds] = unique(keys, 'first');
    blockGroups = [groupIds, blockPositions];
    members = accumarray(groupIds, (1:count).', [], @(x){x});
    for k = numel(representatives):-1:1
        rep = representatives(k);
        local = entries(cuts(rep)+1:cuts(rep+1),3:4);
        shape = shapes(rep,:);
        bitmap = logical(sparse(local(:,1),local(:,2),ones(size(local,1),1),shape(1),shape(2)));
        groups(k,1) = struct('shape',shape,'bitmap',bitmap, ...
            'positions',blockPositions(sort(members{k}),:));
    end
end

function bytes = coefficientBytes(values)
    % Keep full precision of the input class and equate signed zeros.
    if islogical(values), values = uint8(values); end
    values(values == 0) = 0;
    bytes = reshape(typecast(values(:),'uint8'), [], numel(values));
end
