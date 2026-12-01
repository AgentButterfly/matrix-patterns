function result = greedy_periodic_with_holes(T, bounds, varargin)
%GREEDY_PERIODIC_WITH_HOLES Select periodic intervals on one scan sequence.
%   T contains 1-based positions and BOUNDS is [L U], inclusive.
%   Options: PointCost (1), RuleCost (5 or a function of period),
%   HoleCost (1), MinRepetitions (3), MaxPeriod (Inf), and PeriodStrategy
%   ('exhaustive' or 'pair_differences'). The minimum counts all real
%   occurrences within an interval. Gains count only newly covered ones.
    options = periodic_options('holes', false, varargin{:});
    [positions, maxPeriod] = periodic_sequence_input(T, bounds, options.MaxPeriod, options.MinRepetitions);
    result = solve_periodic_holes(positions, maxPeriod, options);
end
