function dt_max = max_time_step_star(web, upw_alpha)
%
% Largest stable time step of the leapfrog star scheme of the 2D waveguide,
% with the terms of the ports, for several weights of the upwind penalties
% (upw_alpha = 0 is the centered flux), as max_time_step_varstar. The step
% from (E, H) at the time n to the time n+1 is G(dt) = I + dt*G1 + dt^2*G2,
% with G1 and G2 linear in upw_alpha, and the largest stable time step is
% found by bisection on the spectral radius of G(dt), computed with dense
% matrices, in (0.1, 1.5)*dt_ref, with dt_ref = 2/sqrt(rho(G2)) the limit of
% the centered flux without the terms of first order in dt. The mass matrices
% are inverted by their Cholesky decompositions, computed once.
%
%   dt_max = max_time_step_star(web, upw_alpha)
%
% web:       matrices of the time loop, output.web of solver_waveguide_transient_mp_2D_star
% upw_alpha: weights of the upwind penalties

    nE = size(web.M1_primal, 1);
    nH = size(web.M0_dual, 1);
    n  = nE + nH;

    dM  = decomposition(web.M1_primal, 'chol');
    dMH = decomposition(web.M0_dual, 'chol');

    % Increments of E and H, without and with the upwind penalties
    dE_0 = @(E, H) dM \ (web.AH*H - web.BE_ports*E);
    dE_a = @(E, H) -(dM \ (web.BE*E));
    dH_E = @(E) dMH \ (web.AE*E);
    dH_a = @(H) -(dMH \ (web.BH*H));

    G1_0 = zeros(n);
    G1_a = zeros(n);
    G2_0 = zeros(n);
    G2_a = zeros(n);
    for j = 1:n
        z = zeros(n, 1);
        z(j) = 1;
        E = z(1:nE);
        H = z(nE+1:end);
        X0 = dE_0(E, H);
        Xa = dE_a(E, H);
        G1_0(:, j) = [X0; dH_E(E)];
        G1_a(:, j) = [Xa; dH_a(H)];
        G2_0(:, j) = [zeros(nE, 1); dH_E(X0)];
        G2_a(:, j) = [zeros(nE, 1); dH_E(Xa)];
    end

    dt_ref = 2/sqrt(max(abs(eig(G2_0))));
    dt_max = zeros(size(upw_alpha));
    for ia = 1:numel(upw_alpha)
        G1 = G1_0 + upw_alpha(ia)*G1_a;
        G2 = G2_0 + upw_alpha(ia)*G2_a;
        stable = @(dt) max(abs(eig(eye(n) + dt*G1 + dt^2*G2))) <= 1 + 1e-6;
        lo = 0.1*dt_ref;
        hi = 1.5*dt_ref;
        for it = 1:12
            mid = 0.5*(lo + hi);
            if stable(mid)
                lo = mid;
            else
                hi = mid;
            end
        end
        dt_max(ia) = lo;
    end

end
