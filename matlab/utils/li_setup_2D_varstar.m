function li = li_setup_2D_varstar(web, part, time_step, upw_alpha, cg_tol)
%
% Data of the locally implicit step of the varstar scheme for the 2D waveguide
% (see li_step_2D_varstar): the dofs and the blocks of the matrices of the
% explicit (ex), neighbour (nb) and implicit (im) patches, as in
% solver_waveguide_li_mp_varstar of geopdes_phd, with BE = BE_ports +
% upw_alpha*G_E/2 and BH = upw_alpha*G_H/2. The locally implicit scheme only
% has the centered flux: the upwind penalties (upw_alpha > 0) are only allowed
% without implicit patches, for the leapfrog scheme.
%
%   li = li_setup_2D_varstar(web, part, time_step, upw_alpha, cg_tol)
%
% web:  matrices of the time loop, output.web of solver_waveguide_li_mp_2D_varstar,
%       with the dofs of every patch
% part: explicit, implicit and neighbour patches (see waveguide_li_partition)

    if upw_alpha ~= 0 && ~isempty(part.implicit)
        error('li_setup_2D_varstar: the locally implicit scheme only has the centered flux');
    end

    li.time_step = time_step;
    li.upw_alpha = upw_alpha;
    li.cg_tol    = cg_tol;

    mats = struct('M1_dual', web.M1_dual, 'M2_primal', web.M2_primal, 'D0_dual', web.D0_dual, ...
                  'D1_primal', web.D1_primal, 'AE', web.AE, 'AH', web.AH, ...
                  'BE', web.BE_ports + upw_alpha*web.BE, 'BH', upw_alpha*web.BH);
    Ktp = struct('K1_primal', {web.K1_primal}, 'K0_dual', {web.K0_dual}, ...
                 'K1_dual', {web.K1_dual}, 'K2_primal', {web.K2_primal});
    li.all = patch_set(1:numel(web.dofs), web.dofs, mats, Ktp);
    li.ex  = patch_set(part.explicit, web.dofs, mats, Ktp);
    li.nb  = patch_set(part.neighbours, web.dofs, mats, Ktp);
    li.im  = patch_set(part.implicit, web.dofs, mats, Ktp);

end

function s = patch_set(patches, dofs, mats, Ktp)
% Dofs of the four fields of a set of patches, blocks of the matrices, rows of
% AE, AH, BE and BH, blocks of AE and AH inside the set (_ss), and Hodge
% matrices of the patches
    s.patches = patches;
    s.D = [zeros(0, 1); vertcat(dofs(patches).D)];
    s.E = [zeros(0, 1); vertcat(dofs(patches).E)];
    s.B = [zeros(0, 1); vertcat(dofs(patches).B)];
    s.H = [zeros(0, 1); vertcat(dofs(patches).H)];
    s.M1_dual   = mats.M1_dual(s.D, s.D);
    s.M2_primal = mats.M2_primal(s.B, s.B);
    s.D0_dual   = mats.D0_dual(s.D, s.H);
    s.D1_primal = mats.D1_primal(s.B, s.E);
    s.AE    = mats.AE(s.H, :);
    s.AH    = mats.AH(s.E, :);
    s.BE    = mats.BE(s.E, :);
    s.BH    = mats.BH(s.H, :);
    s.AE_ss = mats.AE(s.H, s.E);
    s.AH_ss = mats.AH(s.E, s.H);
    s.K1_primal = Ktp.K1_primal(patches);
    s.K0_dual   = Ktp.K0_dual(patches);
    s.K1_dual   = Ktp.K1_dual(patches);
    s.K2_primal = Ktp.K2_primal(patches);
end
