function [st, iter] = li_step_2D_star(li, st, F)
%
% One step of the locally implicit DG scheme (Dolean, Fahs, Fezoui and
% Lanteri) with the star Hodge operators for the 2D waveguide, as in
% solver_waveguide_li_mp_star of geopdes_phd, with the centered flux. E is a
% primal 1-form and H a dual 0-form. With M = M1_primal, M_H = M0_dual and
% the subscripts e and i for the explicit and implicit patches, a step tau
% from E^n, H_e^{n+1/2}, H_i^n is
%
%   M   E_e^{n+1/2} = M E_e^n + (tau/2) (AH_e H^n - BE_e E^n + F_e)       (neighbours)
%   Z   E_i_mid     = M E_i^n + (tau/2) (AH_i (H_e^{n+1/2}, H_i^n + (tau/2) M_H^{-1} AE_i E_e^{n+1/2}) + F_i)
%   M_H H_i^{n+1}   = M_H H_i^n + tau AE_i (E_e^{n+1/2}, E_i_mid)
%   E_i^{n+1}       = 2 E_i_mid - E_i^n
%   M   E_e^{n+1}   = M E_e^n + tau (AH_e H_mid - BE_e E^n + F_e)
%   M_H H_e^{n+3/2} = M_H H_e^{n+1/2} + tau (AE_e E^{n+1} - BH_e H)
%
% with H^n = (H_e^{n+1/2}, H_i^n), H_mid = (H_e^{n+1/2}, (H_i^n + H_i^{n+1})/2),
% E_e^{n+1/2} only in the neighbours, the explicit patches that share a face
% with an implicit one, and
%
%   Z = M - (tau^2/4) AH_ii M_H^{-1} AE_ii,
%
% symmetric and positive definite, since AE_ii = -AH_ii'. BE and BH are the
% terms of the ports and the upwind penalties of li_setup_2D_star, zero with
% implicit patches but for the ports, which must be on explicit patches, and
% they are evaluated at the previous step, as in the leapfrog scheme of
% solver_waveguide_transient_mp_2D_star, which is the step without implicit
% patches. The system of E_i_mid is solved by the conjugate gradient method
% with the mass matrix M as preconditioner, without assembling Z, from the
% initial guess 3/2 E_i^n - 1/2 E_i^{n-1}, and the mass matrices are inverted
% as given by li_setup_2D_star. The fields can have several columns, solved at
% once.
%
%   [st, iter] = li_step_2D_star(li, st, F)
%
% li:   output of li_setup_2D_star
% st:   E, H and E_old (E at the previous step), updated
% F:    source term of the ports at the half step, a column of size nE
% iter: iterations of the conjugate gradient method of the implicit system

    tau = li.time_step;
    ex = li.ex;
    nb = li.nb;
    im = li.im;
    E = st.E;
    H = st.H;
    iter = 0;

    % Neighbours: E_e at the half step, E_e zero in the other patches
    E_half = zeros(size(E));
    if ~isempty(nb.E)
        E_half(nb.E, :) = E(nb.E, :) + 0.5*tau*nb.solve_M(nb.AH*H - nb.BE*E + F(nb.E));
    end

    % Implicit patches: H_i predicted with E_e^{n+1/2}, system of E_i_mid, and H_i
    % at the integer step
    H_mid = H;
    if ~isempty(im.E)
        H_pred = H;
        H_pred(im.H, :) = H(im.H, :) + 0.5*tau*im.solve_MH(im.AE*E_half);
        rhs = im.M*E(im.E, :) + 0.5*tau*(im.AH*H_pred + F(im.E));
        x0  = 1.5*E(im.E, :) - 0.5*st.E_old(im.E, :);
        Z   = @(x) im.M*x - 0.25*tau^2*(im.AH_ss*im.solve_MH(im.AE_ss*x));
        [E_mid, iter] = pcg_cols(Z, rhs, x0, im.solve_M, li.cg_tol);
        E_half(im.E, :) = E_mid;
        H_new = H(im.H, :) + tau*im.solve_MH(im.AE*E_half);
        H_mid(im.H, :) = 0.5*(H(im.H, :) + H_new);
        H(im.H, :) = H_new;
    end

    % Explicit patches: E_e at the integer step. Implicit patches: E_i from E_i_mid.
    % Then H_e at the next half step
    st.E_old = E;
    E(ex.E, :) = E(ex.E, :) + tau*ex.solve_M(ex.AH*H_mid - ex.BE*E + F(ex.E));
    if ~isempty(im.E)
        E(im.E, :) = 2*E_mid - E(im.E, :);
    end
    H(ex.H, :) = H(ex.H, :) + tau*ex.solve_MH(ex.AE*E - ex.BH*H);

    st.E = E;
    st.H = H;

end
