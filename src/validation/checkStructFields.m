function checkStructFields(label, S, requiredFields, sizes)
% CHECKSTRUCTFIELDS Check that required fields exist, are filled and have the right size.
%
%   checkStructFields(label, S, requiredFields, sizes) is the common part of
%   validateObservers and validateTargets. label names the struct in the
%   error messages; sizes.(field) = [rows, columns], where [6, NaN] means a
%   vector of 6 elements (row or column) and [NaN, c] any number of rows.
    if ~isstruct(S) || isempty(S)
        error("spacefield:validation:notStruct", "%s must be a non-empty struct array.", label);
    end
    for name = requiredFields
        if ~isfield(S, name)
            error("spacefield:validation:missingField", "%s has no field .%s.", label, name);
        end
        for k = 1:numel(S)
            value = S(k).(name);
            if isempty(value)
                error("spacefield:validation:missingField", "%s(%d).%s is empty.", label, k, name);
            end
            if ~isfield(sizes, name)
                continue
            end
            expected = sizes.(name);
            if isnan(expected(2))
                ok = isvector(value) && numel(value) == expected(1);
            else
                ok = size(value, 2) == expected(2) && (isnan(expected(1)) || size(value, 1) == expected(1));
            end
            if ~ok
                error("spacefield:validation:wrongSize", "%s(%d).%s has size [%s], expected [%s].", ...
                    label, k, name, num2str(size(value)), replace(num2str(expected), "NaN", "any"));
            end
        end
    end
end
