function [positions, maxPeriod] = periodic_sequence_input(positions, bounds, maxPeriod, minimum)
%PERIODIC_SEQUENCE_INPUT Normalize a sequence of positive scan indices.
    validateattributes(bounds, {'numeric'}, ...
        {'vector','numel',2,'real','finite','integer','positive','nondecreasing'});
    if ~isempty(positions)
        validateattributes(positions, {'numeric'}, ...
            {'vector','real','finite','integer','positive','>=',bounds(1),'<=',bounds(2)});
    end
    positions = unique(double(positions(:)));
    if numel(positions) < minimum
        maxPeriod = 0;
    else
        maxPeriod = min(double(maxPeriod), floor((positions(end) - positions(1)) / (minimum-1)));
    end
end
