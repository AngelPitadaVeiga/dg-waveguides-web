function [geometry, msh, spaces, output] = solver_waveguide_li_mp_2D_star(problem_data, method_data, output_data)
%
% Locally implicit DG solver (scheme of Dolean, Fahs, Fezoui and Lanteri) for
% a 2D multipatch waveguide with an entry and an exit port, with the Hodge
% operators discretized by mass matrices ('star' scheme), as
% solver_waveguide_li_mp_star of geopdes_phd in 2D, with the centered flux
% (the upwind flux only without implicit patches, for the leapfrog scheme). It
% has the interface of solver_waveguide_transient_mp_2D_star,
% whose leapfrog scheme it advances in the explicit patches, and the
% implicit patches are advanced with the Crank-Nicolson rule (see
% li_step_2D_star). The mass matrices are inverted with backslash at every
% step, without factorizations computed once. The ports must be on explicit
% patches. The guide starts at rest.
%
%   [geometry, msh, spaces, output] = solver_waveguide_li_mp_2D_star(problem_data, method_data, output_data)
%
% problem_data: as in solver_waveguide_transient_mp_2D_star
%
% method_data: as in solver_waveguide_transient_mp_2D_star, and
%   implicit_patches: list of implicit patches, [] for none (default) or 'all'
%   cg_tol:           tolerance of the conjugate gradient method (default 1e-10)
%
% output_data:
%   op_energy: 1 -> discrete energy at every time step, 0.5*(E'*M1_primal*E + H'*M0_dual*H)
%   op_web:    1 -> matrices of the time loop in output.web, with the dofs of
%              every patch and the partition of the patches, to export the
%              case to the web page (see write_web_case)
%
% The amplitudes of the mode on both ports at every time step are given in
% output.c_entry (incident and reflected) and output.c_exit (transmitted), and
% the iterations of the conjugate gradient method in output.iter_cg.

    % Extract the fields from the data structures into local variables
    data_names = fieldnames(problem_data);
    for iopt = 1:numel(data_names)
        eval([data_names{iopt} '= problem_data.(data_names{iopt});']);
    end
    data_names = fieldnames(method_data);
    for iopt = 1:numel(data_names)
        eval([data_names{iopt} '= method_data.(data_names{iopt});']);
    end
    if nargin < 3
        output_data = struct();
    end
    data_names = fieldnames(output_data);
    for iopt = 1:numel(data_names)
        eval([data_names{iopt} '= output_data.(data_names{iopt});']);
    end

    % Default values of the optional parameters
    if ~exist('op_mod', 'var')
        op_mod = 1;
        method_data.op_mod = op_mod;
    end
    if ~exist('flux', 'var')
        flux = 'centered';
    end
    if ~exist('upw_alpha', 'var')
        upw_alpha = 1;
    end
    if ~exist('op_energy', 'var')
        op_energy = 0;
    end
    if ~exist('op_web', 'var')
        op_web = 0;
    end
    if ~exist('implicit_patches', 'var')
        implicit_patches = [];
    end
    if ~exist('cg_tol', 'var')
        cg_tol = 1e-10;
    end

    if op_mod ~= 1
        error('solver_waveguide_li_mp_2D_star: the ports need the modified dual sequence (op_mod = 1)');
    end

    % Computational time of the setup, until the time loop
    t_setup = tic;

    % Geometry, with the ports as boundaries, and spaces of the primal and dual
    % sequences, with the dual spaces also modified at the ports
    [geometry, boundaries, interfaces, ~, boundary_interfaces] = mp_geo_load(geo_name);
    npatch = numel(geometry);
    bnd_ptc  = [boundaries.patches];
    bnd_side = [boundaries.faces];
    entry_side = find(ismember([bnd_ptc(:) bnd_side(:)], entry_port, 'rows'))';
    exit_side  = find(ismember([bnd_ptc(:) bnd_side(:)], exit_port, 'rows'))';
    port_sides = [entry_side exit_side];
    [msh, spaces] = sp_derham_mp(geometry, boundaries, interfaces, boundary_interfaces, method_data, port_sides);

    Xh1_primal = spaces.Xh1_primal;
    Xh0_dual   = spaces.Xh0_dual;

    % Boundaries: PEC walls and ports
    wall_side = setdiff(1:numel(boundaries), port_sides);
    ext_boundaries = ext_boundaries_sp(npatch, boundaries(wall_side));
    port_bnd = {ext_boundaries_sp(npatch, boundaries(entry_side)), ext_boundaries_sp(npatch, boundaries(exit_side))};

    % Internal dofs of E, which vanish on the PEC walls
    gnum = Xh1_primal.boundary.gnum;
    ext_dofs_Xh1_primal = unique(Xh1_primal.boundary.dofs(cell2mat(cellfun(@(g) g(:), reshape(gnum(wall_side), 1, []), 'UniformOutput', false).')));
    int_dofs_Xh1_primal = setdiff(1:Xh1_primal.ndof, ext_dofs_Xh1_primal);

    % Mass matrices with material coefficients
    M1_primal = op_u_v_mp_fast(Xh1_primal, Xh1_primal, msh, c_elec_perm);
    M0_dual   = op_u_v_mp_fast(Xh0_dual, Xh0_dual, msh, c_magn_perm);
    M1_primal = 0.5*(M1_primal + M1_primal');
    M0_dual   = 0.5*(M0_dual + M0_dual');
    M1_primal_int = M1_primal(int_dofs_Xh1_primal, int_dofs_Xh1_primal);
    clear M1_primal

    % Interface matrices of the numerical flux, with the impedance eta = sqrt(mu/eps)
    % in the averages of the traces, the upwind penalties for upw_alpha = 1 (for
    % the leapfrog scheme), and the trace of H on the ports
    eta = @(x, y, ind) sqrt(c_magn_perm(x, y, ind)./c_elec_perm(x, y, ind));
    [AE, AH, BE_1, BH_1] = flux_matrices(spaces, msh, interfaces, ext_boundaries, int_dofs_Xh1_primal, 'upwind', 1, 'star', eta);
    ports_ptc = cellfun(@(s1, s2) [s1 s2], port_bnd{1}, port_bnd{2}, 'UniformOutput', false);
    [~, ~, ~, P] = flux_fast_2D(Xh1_primal, Xh0_dual, msh, [], ports_ptc, eta);
    AH = AH + P(:, int_dofs_Xh1_primal)';
    clear P

    % Admittance term of both ports, source term without u(t), and modal
    % projection vectors of the amplitudes on the ports
    [BE_ports, f_port, g_port] = port_tem_2D(Xh1_primal, msh, port_bnd, @(x, y, ind) 1./eta(x, y, ind));
    BE_ports = BE_ports(int_dofs_Xh1_primal, int_dofs_Xh1_primal);
    b = -2*f_port{1}(int_dofs_Xh1_primal);
    g_entry = -g_port{1}(int_dofs_Xh1_primal);
    g_exit  =  g_port{2}(int_dofs_Xh1_primal);

    % Dofs of E and H in every patch, partition of the patches and matrices of
    % the step
    dofs = struct('E', {}, 'H', {});
    for iptc = 1:npatch
        dofs(iptc).E = find(ismember(int_dofs_Xh1_primal, Xh1_primal.gnum{iptc}))';
        dofs(iptc).H = Xh0_dual.gnum{iptc}(:);
    end
    part = waveguide_li_partition(npatch, interfaces, implicit_patches);
    if any(ismember(part.implicit, [entry_port(:, 1); exit_port(:, 1)]))
        error('solver_waveguide_li_mp_2D_star: the ports must be on explicit patches');
    end
    web = struct('M1_primal', M1_primal_int, 'M0_dual', M0_dual, 'AE', AE, 'AH', AH, ...
        'BE', BE_1, 'BH', BH_1, 'BE_ports', BE_ports, 'b', b, 'g_entry', g_entry, 'g_exit', g_exit, ...
        'int_dofs_Xh1_primal', int_dofs_Xh1_primal, 'dofs', {dofs}, 'part', part);
    if ~strcmp(flux, 'upwind')
        upw_alpha = 0;
    end
    li = li_setup_2D_star(web, dofs, part, time_step, upw_alpha, cg_tol, 0);

    N = max(1, round(time_end/time_step));

    % Initial data at rest. E is at integer times, and H is staggered by half a
    % time step in the explicit patches
    st.E = zeros(numel(int_dofs_Xh1_primal), 1);
    st.H = zeros(Xh0_dual.ndof, 1);
    st.E_old = st.E;

    c_entry = zeros(N+1, 1);
    c_exit  = zeros(N+1, 1);
    if op_energy == 1
        energy = zeros(N+1, 1);
    end
    iter_cg = zeros(N, 1);
    t_v = zeros(N, 1);

    t_setup = toc(t_setup);

    % Time loop
    for n = 1:N

        tic

        src = u_signal((n-0.5)*time_step)*b;
        [st, iter_cg(n)] = li_step_2D_star(li, st, src);

        if op_energy == 1
            energy(n+1) = 0.5*(st.E'*M1_primal_int*st.E + st.H'*M0_dual*st.H);
        end

        c_entry(n+1) = g_entry'*st.E;
        c_exit(n+1)  = g_exit'*st.E;

        t_v(n) = toc;

    end

    output.t_mean   = mean(t_v);
    output.t_median = median(t_v);
    output.t_setup  = t_setup;
    output.t_loop   = sum(t_v);

    output.E_end = zeros(Xh1_primal.ndof, 1);
    output.E_end(int_dofs_Xh1_primal) = st.E;
    output.H_end = st.H;

    output.tvec    = (0:N)'*time_step;
    output.c_entry = c_entry;
    output.c_exit  = c_exit;
    output.iter_cg = iter_cg;

    if op_energy == 1
        output.energy = energy;
    end

    if op_web == 1
        output.web = web;
    end

end
