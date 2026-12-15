function stars = significance_p(p)
    % p-value 

    if p > 0.05
        stars = 'ns';
    elseif p > 0.01
        stars = '*';
    else
        %stars = ['*', repmat('*', 1, floor(-log10(p)) - 1)];
        stars = sprintf('p = %g', p);
    end
end

