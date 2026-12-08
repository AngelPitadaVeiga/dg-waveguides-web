function dt_max = max_time_step_li_star(web, dofs, part, upw_alpha, dt_start)
%
% Largest stable time step of the locally implicit star scheme of the 2D
% waveguide (see li_step_2D_star), with the terms of the ports, for several
% weights of the upwind penalties (upw_alpha = 0 is the centered flux, the
% only one of the locally implicit scheme), with the partition of the patches
% part; without implicit patches, the scheme is the leapfrog scheme. As
% max_time_step_li_varstar: a time step is taken as stable if, from four
% random initial data, the energy 0.5*(E'*M1_primal*E + H'*M0_dual*H) of 150
% steps without sources, with the implicit systems solved to 1e-8, stays below
% 100 times its initial value. The time step is increased (or decreased) by
% factors of 1.5 from dt_start until the limit is bracketed, and then found by
% bisection, to 1%. The mass matrices are inverted by their Cholesky
% decompositions, computed once.
%
%   dt_max = max_time_step_li_star(web, dofs, part, upw_alpha, dt_start)
%
% web:      matrices of the time loop, output.web of solver_waveguide_transient_mp_2D_star
% dofs:     dofs of E (among the internal ones) and of H of every patch
% part:     explicit, implicit and neighbour patches (see waveguide_li_partition)
% dt_start: time step from which the search starts

    nE = size(web.M1_primal, 1);
    nH = size(web.M0_dual, 1);
    rng(1);
    X0 = randn(nE + nH, 4);

    dt_max = zeros(size(upw_alpha));
    for ia = 1:numel(upw_alpha)
        stable = @(dt) is_stable(web, dofs, part, dt, upw_alpha(ia), X0, nE);
        lo = dt_start;
        while ~stable(lo)
            lo = lo/1.5;
        end
        hi = 1.5*lo;
        while stable(hi)
            lo = hi;
            hi = 1.5*hi;
        end
        while hi - lo > 0.01*lo
            mid = 0.5*(lo + hi);
            if stable(mid)
                lo = mid;
            else
                hi = mid;
            end
        end
        dt_max(ia) = lo;
        dt_start = lo;
    end

end

function ok = is_stable(web, dofs, part, dt, upw_alpha, X0, nE)
% Growth of the energy in 150 steps from the initial data X0
    li = li_setup_2D_star(web, dofs, part, dt, upw_alpha, 1e-8, 1);
    st.E = X0(1:nE, :);
    st.H = X0(nE+1:end, :);
    st.E_old = st.E;
    energy = @(st) sum(st.E.*(web.M1_primal*st.E), 1) + sum(st.H.*(web.M0_dual*st.H), 1);
    e0 = energy(st);
    ok = true;
    for n = 1:150
        st = li_step_2D_star(li, st, zeros(nE, 1));
        if mod(n, 25) == 0
            e = energy(st);
            if any(~isfinite(e)) || any(e > 100*e0)
                ok = false;
                return
            end
        end
    end
end
