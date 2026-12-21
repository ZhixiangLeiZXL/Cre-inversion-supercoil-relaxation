function sim_fraction = inversion_fitfun(x, t)

global S_tot E_tot

% Initially all DNA and Cre are free. Concentrations are in nM.
y0 = [S_tot; E_tot; zeros(13,1)];

tspan = [0, max(t)];
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);

try
    sol = ode15s(@(t,y) f(t,y,x), tspan, y0, options);
    Y = deval(sol, t)';

    % The gel observable pools PSC and all downstream product states.
    observed_product = sum(Y(:,9:15), 2);   % PSC + all product states

    product = observed_product;

    sim_fraction = product / S_tot;
    sim_fraction = sim_fraction(:);

catch ME
    warning('ODE failed for x = [%g %g %g %g %g %g]. Error: %s', ...
        x(1), x(2), x(3), x(4), x(5), x(6), ME.message);

    sim_fraction = nan(size(t(:)));
end

end
