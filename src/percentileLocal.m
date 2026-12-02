function q = percentileLocal(x,pct)
x = sort(x(:));
if isempty(x)
    q = NaN;
    return
end
idx = 1+(numel(x)-1)*pct/100;
i0 = floor(idx);
i1 = ceil(idx);
if i0==i1
    q = x(i0);
else
    q = x(i0)+(idx-i0)*(x(i1)-x(i0));
end
end
