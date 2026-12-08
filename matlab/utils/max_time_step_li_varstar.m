function dt_max = max_time_step_li_varstar(web, part, upw_alpha, dt_start)
%
% Largest stable time step of the locally implicit varstar scheme of the 2D
% waveguide (see li_step_2D_varstar), with the terms of the ports, for several
% weights of the upwind penalties (upw_alpha = 0 is the centered flux, the
% only one of the locally implicit scheme), with the partition of the patches
% part; without implicit patches, the scheme is the leapfrog scheme. A time step is taken as stable if, from four random
% initial data, the energy 0.5*(D'*M1_dual*D + B'*M2_primal*B) of 150 steps
% without sources, with the implicit systems solved to 1e-8, stays below 100
% times its initial value: above the limit the spectral radius of the step
% quickly exceeds 1.016. The time step is increased (or decreased) by factors
% of 1.5 from dt_start until the limit is bracketed, and then found by
% bisection, to 1%.
%
%   dt_max = max_time_step_li_varstar(web, part, upw_alpha, dt_start)
%
% web:      matrices of the time loop, output.web of solver_waveguide_li_mp_2D_varstar
% part:     explicit, implicit and neighbour patches (see waveguide_li_partition)
% dt_start: time step from which the search starts

    nD = size(web.D0_dual, 1);
    nB = size(web.D1_primal, 1);
    nE = numel(web.int_dofs_Xh1_primal);
    rng(1);
    X0 = randn(nD + nB, 4);

    dt_max = zeros(size(upw_alpha));
    for ia = 1:numel(upw_alpha)
        stable = @(dt) is_stable(web, part, dt, upw_alpha(ia), X0, nD, nE);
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

function ok = is_stable(web, part, dt, upw_alpha, X0, nD, nE)
% Growth of the energy in 150 steps from the initial data X0
    li = li_setup_2D_varstar(web, part, dt, upw_alpha, 1e-8);
    st.D = X0(1:nD, :);
    st.B = X0(nD+1:end, :);
    st.E = op_hodge_inv_mp(web.M1_dual*st.D, web.K1_primal);
    st.H = op_hodge_inv_mp(web.M2_primal*st.B, web.K0_dual);
    st.D_old = st.D;
    energy = @(st) sum(st.D.*(web.M1_dual*st.D), 1) + sum(st.B.*(web.M2_primal*st.B), 1);
    e0 = energy(st);
    ok = true;
    for n = 1:150
        st = li_step_2D_varstar(li, st, zeros(nE, 1));
        if mod(n, 25) == 0
            e = energy(st);
            if any(~isfinite(e)) || any(e > 100*e0)
                ok = false;
                return
            end
        end
    end
end
