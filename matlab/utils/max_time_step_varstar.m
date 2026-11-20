function dt_max = max_time_step_varstar(web, upw_alpha)
%
% Largest stable time step of the leapfrog varstar scheme of the 2D waveguide,
% with the terms of the ports, for several weights of the upwind penalties
% (upw_alpha = 0 is the centered flux). The step from (D, B) at the time n to
% the time n+1 is G(dt) = I + dt*G1 + dt^2*G2, with G1 and G2 linear in
% upw_alpha, and the largest stable time step is found by bisection on the
% spectral radius of G(dt), computed with dense matrices, in (0.1, 1.5)*dt_ref,
% with dt_ref = 2/sqrt(rho(G2)) the limit of the centered flux without the
% terms of first order in dt.
%
%   dt_max = max_time_step_varstar(web, upw_alpha)
%
% web:       matrices of the time loop, output.web of solver_waveguide_transient_mp_2D_varstar
% upw_alpha: weights of the upwind penalties

    nD = size(web.D0_dual, 1);
    nB = size(web.D1_primal, 1);
    n  = nD + nB;

    E_of_D = @(D) op_hodge_vector_inv_mp(web.M1_dual*D, web.K1_primal);
    H_of_B = @(B) op_hodge_vector_inv_mp(web.M2_primal*B, web.K0_dual);

    % Increments of D and B, without and with the upwind penalties
    dD_0 = @(E, H) web.D0_dual*H - op_hodge_vector_inv_mp(web.AH*H + web.BE_ports*E, web.K1_dual);
    dD_a = @(E, H) -op_hodge_vector_inv_mp(web.BE*E, web.K1_dual);
    dB_E = @(E) op_hodge_vector_inv_mp(web.AE*E, web.K2_primal) - web.D1_primal*E;
    dB_a = @(H) -op_hodge_vector_inv_mp(web.BH*H, web.K2_primal);

    G1_0 = zeros(n);
    G1_a = zeros(n);
    G2_0 = zeros(n);
    G2_a = zeros(n);
    for j = 1:n
        z = zeros(n, 1);
        z(j) = 1;
        E = E_of_D(z(1:nD));
        H = H_of_B(z(nD+1:end));
        X0 = dD_0(E, H);
        Xa = dD_a(E, H);
        G1_0(:, j) = [X0; dB_E(E)];
        G1_a(:, j) = [Xa; dB_a(H)];
        G2_0(:, j) = [zeros(nD, 1); dB_E(E_of_D(X0))];
        G2_a(:, j) = [zeros(nD, 1); dB_E(E_of_D(Xa))];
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
