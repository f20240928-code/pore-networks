function val = getFieldSafe(s, field)
    if isfield(s,field)
        val = s.(field);
    else
        val = [];
    end
end

function slice = getTimeSlice(mat,t,n)
    if isempty(mat)
        slice = [];
        return;
    end

    if size(mat,2) >= t
        slice = mat(:,t);
    else
        slice = mat(:,end);
    end

    if length(slice) ~= n
        slice = zeros(n,1);
    end
end

function out = getStructSafe(arr,t)
    if isempty(arr)
        out = struct();
        return;
    end

    if length(arr) >= t
        out = arr(t);
    else
        out = arr(end);
    end
end

function x = normalizeSafe(x)
    xmin = min(x);
    xmax = max(x);
    if xmax - xmin < 1e-12
        x = zeros(size(x));
    else
        x = (x - xmin) / (xmax - xmin);
    end
end