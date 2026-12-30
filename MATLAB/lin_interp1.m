function y = lin_interp1(x, v, xi)
% Linear interpolation, end values held outside the range.
n = numel(x);
if xi <= x(1)
    y = v(1);
elseif xi >= x(n)
    y = v(n);
else
    lo = 1; hi = n;
    while hi - lo > 1
        mid = floor((lo + hi)/2);
        if x(mid) <= xi, lo = mid; else, hi = mid; end
    end
    y = v(lo) + (v(hi) - v(lo))*(xi - x(lo))/(x(hi) - x(lo));
end
end
