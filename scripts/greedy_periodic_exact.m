function result = greedy_periodic_exact(T, bounds, varargin)
%GREEDY_PERIODIC_EXACT Find maximal exact intervals and select a cover.
%   T contains 1-based positions and BOUNDS is [L U], inclusive.
%   Options: PointCost (1), RuleCost (5 or a function of a candidate struct),
%   MinRepetitions (3), and MaxPeriod (Inf). The result includes all maximal
%   candidates. Their positions are first:period:last.
    options = periodic_options('exact', false, varargin{:});
    [positions, maxPeriod] = periodic_sequence_input(T, bounds, options.MaxPeriod, options.MinRepetitions);
    result = solve_periodic_exact(positions, maxPeriod, options);
end
