function [st, iter] = li_step_2D_varstar(li, st, F)
%
% One step of the locally implicit DG scheme (Dolean, Fahs, Fezoui and
% Lanteri) with the varstar Hodge operators for the 2D waveguide, as in
% solver_waveguide_li_mp_varstar of geopdes_phd, with the upwind penalties. E
% is a primal 1-form, H a dual 0-form, D a dual 1-form and B a primal 2-form,
%
%   E = Ki(D) = K1_primal^{-1} M1_dual D,   H = Hi(B) = K0_dual^{-1} M2_primal B,
%   Cd(H, E) = D0_dual H + K1_dual^{-1} (F - AH H - BE E),
%   Cr(E, H) = D1_primal E - K2_primal^{-1} (AE E - BH H),
%
% with BE and BH the penalties of li_setup_2D_varstar. D is at the integer
% steps, B at the half steps in the explicit patches and at the integer steps
% in the implicit ones, and a step tau from D^n, B_e^{n+1/2}, B_i^n is
%
%   E_e^{n+1/2} = Ki(D_e^n + (tau/2) Cd_e(H^n, E^n))                  (neighbours)
%   R B_i_mid   = B_i^n - (tau/2) Cr_i(E_e^{n+1/2} + Ki(D_i_mid), H_e^{n+1/2})
%   Z D_i_mid   = D_i^n + (tau/2) Cd_i(H_e^{n+1/2} + Hi(R^{-1}(B_i^n - (tau/2) Cr_i(E_e^{n+1/2}))), E_e^{n+1/2})
%   D_i^{n+1}   = 2 D_i_mid - D_i^n,   B_i^{n+1} = 2 B_i_mid - B_i^n
%   D_e^{n+1}   = D_e^n + tau Cd_e(H_mid, E^n)
%   B_e^{n+3/2} = B_e^{n+1/2} - tau Cr_e(E^{n+1}, H_mid)
%
% with H^n = H_e^{n+1/2} + H_i^n, H_mid = H_e^{n+1/2} + Hi(B_i_mid), R = I +
% (tau/2) K2_primal^{-1} BH_ii Hi and
%
%   Z = I + (tau/2) K1_dual^{-1} BE_ii Ki + (tau^2/4) Cd_ii Hi R^{-1} Cr_ii Ki,
%
% self-adjoint and positive definite in the inner product of M1_dual. The
% penalties of the explicit patches, with the terms of the ports, are
% evaluated at the previous step, as in the leapfrog scheme of
% solver_waveguide_transient_mp_2D_varstar, which is the step without
% implicit patches. The system of D_i_mid is solved by the conjugate gradient
% method in the inner product of M1_dual (see hdg_cn_pcg_inner of
% geopdes_phd), without assembling Z, from the initial guess 3/2 D_i^n - 1/2
% D_i^{n-1}. The fields can have several columns, solved at once.
%
%   [st, iter] = li_step_2D_varstar(li, st, F)
%
% li:   output of li_setup_2D_varstar
% st:   D, B, E, H and D_old (D at the previous step), updated
% F:    source term of the ports at the half step, a column of size nE
% iter: iterations of the conjugate gradient method

    tau = li.time_step;
    ex = li.ex;
    nb = li.nb;
    im = li.im;
    D = st.D;
    B = st.B;
    E = st.E;
    H = st.H;
    iter = 0;

    % Neighbours: E_e at the half step, E_e zero in the other patches
    E_half = zeros(size(E));
    if ~isempty(nb.E)
        E_half(nb.E, :) = Ki(nb, D(nb.D, :) + 0.5*tau*Cd(nb, H, E, F));
    end

    % Implicit patches: H_i predicted with E_e^{n+1/2}, system of D_i_mid, and B_i
    % at the integer step
    H_mid = H;
    if ~isempty(im.D)
        H_x = H;
        H_x(im.H, :) = 0;
        H_pred = H_x;
        H_pred(im.H, :) = Hi(im, r_inv(li, B(im.B, :) - 0.5*tau*Cr(im, E_half, H_x)));
        rhs = D(im.D, :) + 0.5*tau*Cd(im, H_pred, E_half, F);
        x0  = 1.5*D(im.D, :) - 0.5*st.D_old(im.D, :);
        [D_mid, iter] = cg_inner(@(x) z_product(li, x), im.M1_dual, rhs, x0, li.cg_tol);
        E_half(im.E, :) = Ki(im, D_mid);
        B_mid = r_inv(li, B(im.B, :) - 0.5*tau*Cr(im, E_half, H_x));
        H_mid(im.H, :) = Hi(im, B_mid);
        B(im.B, :) = 2*B_mid - B(im.B, :);
        H(im.H, :) = Hi(im, B(im.B, :));
    end

    % Explicit patches: D_e at the integer step. Implicit patches: D_i from D_i_mid.
    % Then E from D, and B_e and H_e at the next half step
    st.D_old = D;
    D(ex.D, :) = D(ex.D, :) + tau*Cd(ex, H_mid, E, F);
    if ~isempty(im.D)
        D(im.D, :) = 2*D_mid - D(im.D, :);
    end
    E = Ki(li.all, D);
    B(ex.B, :) = B(ex.B, :) - tau*Cr(ex, E, H_mid);
    H(ex.H, :) = Hi(ex, B(ex.B, :));

    st.D = D;
    st.B = B;
    st.E = E;
    st.H = H;

end

function E = Ki(s, D)
% Electric field of a set of patches, E = K1_primal^{-1} M1_dual D
    E = op_hodge_inv_mp(s.M1_dual*D, s.K1_primal);
end

function H = Hi(s, B)
% Magnetic field of a set of patches, H = K0_dual^{-1} M2_primal B
    H = op_hodge_inv_mp(s.M2_primal*B, s.K0_dual);
end

function c = Cd(s, H, E, F)
% Curl of Ampere's law on a set of patches, D0_dual H + K1_dual^{-1} (F - AH H - BE E)
    c = s.D0_dual*H(s.H, :) + op_hodge_inv_mp(F(s.E) - s.AH*H - s.BE*E, s.K1_dual);
end

function c = Cr(s, E, H)
% Curl of Faraday's law on a set of patches, D1_primal E - K2_primal^{-1} (AE E - BH H)
    c = s.D1_primal*E(s.E, :) - op_hodge_inv_mp(s.AE*E - s.BH*H, s.K2_primal);
end

function y = r_inv(li, y)
% R^{-1} y, with the Woodbury formula of li_setup_2D_varstar
    if isempty(li.R.idx)
        return
    end
    h = Hi(li.im, y);
    g = zeros(size(y));
    g(li.R.idx, :) = li.R.W*(li.R.dC \ h(li.R.idx, :));
    y = y - li.R.c*op_hodge_inv_mp(g, li.im.K2_primal);
end

function y = z_product(li, x)
% Product by Z = I + (tau/2) K1_dual^{-1} BE_ii Ki + (tau^2/4) Cd_ii Hi R^{-1} Cr_ii Ki,
% with the curls inside the set of implicit patches
    s = li.im;
    tau = li.time_step;
    e = Ki(s, x);
    h = Hi(s, r_inv(li, s.D1_primal*e - op_hodge_inv_mp(s.AE_ss*e, s.K2_primal)));
    c = s.D0_dual*h - op_hodge_inv_mp(s.AH_ss*h, s.K1_dual);
    y = x + 0.25*tau^2*c + 0.5*tau*op_hodge_inv_mp(s.BE_ss*e, s.K1_dual);
end

function [x, iter] = cg_inner(Z, Mt, w, x0, tol)
% Conjugate gradient method for Z x = w in the inner product of Mt, as
% hdg_cn_pcg_inner of geopdes_phd with the preconditioner Mt, column by column:
% each column stops when the Euclidean norm of its residual w - Z x is below tol
% times that of w
    maxit = 10000;
    x = x0;
    z = w - Z(x);
    r = Mt*z;
    p = zeros(size(w));
    oldtau = ones(1, size(w, 2));
    nw  = vecnorm(w);
    act = find(vecnorm(z) > tol*nw);
    iter = 0;
    while ~isempty(act) && iter < maxit
        tau  = sum(z(:, act).*r(:, act), 1);
        beta = tau./oldtau(act);
        oldtau(act) = tau;
        p(:, act) = z(:, act) + beta.*p(:, act);
        Zp = Z(p(:, act));
        q  = Mt*Zp;
        alpha = tau./sum(p(:, act).*q, 1);
        x(:, act) = x(:, act) + alpha.*p(:, act);
        z(:, act) = z(:, act) - alpha.*Zp;
        r(:, act) = r(:, act) - alpha.*q;
        act = act(vecnorm(z(:, act)) > tol*nw(act));
        iter = iter + 1;
    end
    if iter >= maxit
        warning('li_step_2D_varstar:convergence', 'maximum number of iterations (%d) reached', maxit);
    end
end
