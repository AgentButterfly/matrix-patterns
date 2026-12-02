function options = periodic_options(method, matrixInput, varargin)
%PERIODIC_OPTIONS Parse the shared and method-specific name-value options.
    parser = inputParser;
    parser.PartialMatching = false;
    addParameter(parser, 'PointCost', 1, @(x) validCost(x) && x > 0);
    addParameter(parser, 'RuleCost', 5, @(x) validCost(x) || isa(x, 'function_handle'));
    addParameter(parser, 'MinRepetitions', 3, ...
        @(x) validCost(x) && x >= 2 && x == fix(x));
    addParameter(parser, 'MaxPeriod', Inf, ...
        @(x) isnumeric(x) && isscalar(x) && isreal(x) && x >= 1 && x == fix(x));
    if matrixInput
        addParameter(parser, 'Grouping', 'support', ...
            @(x) (ischar(x) || (isstring(x) && isscalar(x))) && ...
            any(strcmp(x, {'support','exact'})));
    end
    if strcmp(method, 'holes')
        addParameter(parser, 'HoleCost', 1, @validCost);
        addParameter(parser, 'PeriodStrategy', 'exhaustive', ...
            @(x) (ischar(x) || (isstring(x) && isscalar(x))) && ...
            any(strcmp(x, {'exhaustive','pair_differences'})));
    end
    parse(parser, varargin{:});
    options = parser.Results;
    options.PointCost = double(options.PointCost);
    options.MinRepetitions = double(options.MinRepetitions);
    if isnumeric(options.RuleCost), options.RuleCost = double(options.RuleCost); end
    if isfield(options, 'HoleCost'), options.HoleCost = double(options.HoleCost); end
end

function valid = validCost(x)
    valid = isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && x >= 0;
end
