function X = bl_check_array(X, ncols, name, layout)
%BL_CHECK_ARRAY  Check that X is a real numeric N-by-ncols array (ncols may list several allowed widths) and
%   return it as double. Integer and single input are converted, so integer arithmetic never rounds a result.
%   Error identifiers: BrouwerLyddane:class (not real numeric, e.g. complex or text), BrouwerLyddane:size.
if ~(isnumeric(X) && isreal(X))
    if isnumeric(X)
        error('BrouwerLyddane:class', '%s must be real (it has an imaginary part).', name);
    end
    error('BrouwerLyddane:class', '%s must be a real numeric array (got %s).', name, class(X));
end
if ndims(X) ~= 2 || ~any(size(X, 2) == ncols)
    w = sprintf('%d or ', ncols); w = w(1:end-4);
    error('BrouwerLyddane:size', '%s must be N-by-%s %s (one state per row).', name, w, layout);
end
X = double(X);
end
