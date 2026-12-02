function report = mine_periodic_supports_holes(A, b, varargin)
%MINE_PERIODIC_SUPPORTS_HOLES Mine support progressions with exceptions.
%   REPORT contains support groups and independent row, column and diagonal
%   sequences in 1-based block coordinates. Grouping is 'support' by default
%   or 'exact' for equal supports and coefficient values. Other options match
%   GREEDY_PERIODIC_WITH_HOLES.
    options = periodic_options('holes', true, varargin{:});
    report = mine_periodic_supports(A, b, options, @solve_periodic_holes);
end
