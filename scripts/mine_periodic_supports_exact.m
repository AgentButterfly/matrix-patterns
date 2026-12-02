function report = mine_periodic_supports_exact(A, b, varargin)
%MINE_PERIODIC_SUPPORTS_EXACT Mine maximal exact support intervals.
%   REPORT contains support groups and independent row, column and diagonal
%   sequences in 1-based block coordinates. Grouping is 'support' by default
%   or 'exact' for equal supports and coefficient values. Other options match
%   GREEDY_PERIODIC_EXACT.
    options = periodic_options('exact', true, varargin{:});
    report = mine_periodic_supports(A, b, options, @solve_periodic_exact);
end
