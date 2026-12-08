function li = li_setup_2D_star(web, dofs, part, time_step, upw_alpha, cg_tol, op_chol)
%
% Data of the locally implicit step of the star scheme for the 2D waveguide
% (see li_step_2D_star): the dofs and the blocks of the matrices of the
% explicit (ex), neighbour (nb) and implicit (im) patches, as in
% solver_waveguide_li_mp_star of geopdes_phd, with BE = BE_ports +
% upw_alpha*G_E/2 and BH = upw_alpha*G_H/2, and the solutions with the mass
% matrices of every set of patches. The locally implicit scheme only has the
% centered flux: the upwind penalties (upw_alpha > 0) are only allowed without
% implicit patches, for the leapfrog scheme.
%
%   li = li_setup_2D_star(web, dofs, part, time_step, upw_alpha, cg_tol, op_chol)
%
% web:      matrices of the time loop, output.web of solver_waveguide_transient_mp_2D_star
% dofs:     dofs of E (among the internal ones) and of H of every patch
% part:     explicit, implicit and neighbour patches (see waveguide_li_partition)
% cg_tol:   tolerance of the conjugate gradient method of the implicit system
% op_chol:  1 -> Cholesky decompositions of the mass matrices, computed once
%           (for the search of the stable time step), 0 -> backslash from
%           scratch at every solution

    if upw_alpha ~= 0 && ~isempty(part.implicit)
        error('li_setup_2D_star: the locally implicit scheme only has the centered flux');
    end

    li.time_step = time_step;
    li.cg_tol    = cg_tol;

    mats = struct('M1_primal', web.M1_primal, 'M0_dual', web.M0_dual, 'AE', web.AE, 'AH', web.AH, ...
                  'BE', web.BE_ports + upw_alpha*web.BE, 'BH', upw_alpha*web.BH);
    li.all = patch_set(1:numel(dofs), dofs, mats, op_chol);
    li.ex  = patch_set(part.explicit, dofs, mats, op_chol);
    li.nb  = patch_set(part.neighbours, dofs, mats, op_chol);
    li.im  = patch_set(part.implicit, dofs, mats, op_chol);

end

function s = patch_set(patches, dofs, mats, op_chol)
% Dofs of E and H of a set of patches, blocks of the mass matrices, rows of
% AE, AH, BE and BH, blocks of AE and AH inside the set (_ss), and solutions
% with the mass matrices, x = solve_M(r) and x = solve_MH(r)
    s.patches = patches;
    s.E = [zeros(0, 1); vertcat(dofs(patches).E)];
    s.H = [zeros(0, 1); vertcat(dofs(patches).H)];
    s.M  = mats.M1_primal(s.E, s.E);
    s.MH = mats.M0_dual(s.H, s.H);
    s.AE    = mats.AE(s.H, :);
    s.AH    = mats.AH(s.E, :);
    s.BE    = mats.BE(s.E, :);
    s.BH    = mats.BH(s.H, :);
    s.AE_ss = mats.AE(s.H, s.E);
    s.AH_ss = mats.AH(s.E, s.H);
    if isempty(patches)
        return
    end
    if op_chol == 1
        dM  = decomposition(s.M, 'chol');
        dMH = decomposition(s.MH, 'chol');
        s.solve_M  = @(r) dM \ r;
        s.solve_MH = @(r) dMH \ r;
    else
        M  = s.M;
        MH = s.MH;
        s.solve_M  = @(r) M \ r;
        s.solve_MH = @(r) MH \ r;
    end
end
