function [geometry, msh, spaces, output] = solver_waveguide_transient_mp_2D_star(problem_data, method_data, output_data)
%
% Explicit leapfrog DG solver for a 2D multipatch waveguide with an entry and
% an exit port, with the Hodge operators discretized by mass matrices ('star'
% scheme). E is a primal 1-form (Xh1_primal) and H a dual 0-form (Xh0_dual),
% as in solver_maxwell_mp_2D_star, and the update is written in terms of
% KD = M1_primal(eps)*E and KB = M0_dual(mu)*H, so only the mass matrices
% M1_primal and M0_dual are inverted, with backslash at every step, without
% factorizations computed once. The walls are PEC, and the ports carry
% the TEM mode of the parallel plate guide, whose admittance Y = sqrt(eps/mu)
% does not depend on the frequency: the trace of H on the ports is replaced
% by the admittance term, as in solver_waveguide_transient_mp_2D_varstar,
% evaluated at the previous time step, and the incident mode is injected
% through the entry port with the time signal u(t). The dual spaces must be
% modified at the interfaces and at the ports (op_mod = 1). The guide starts
% at rest.
%
%   [geometry, msh, spaces, output] = solver_waveguide_transient_mp_2D_star(problem_data, method_data, output_data)
%
% problem_data: as in solver_waveguide_transient_mp_2D_varstar
%
% method_data: as in solver_waveguide_transient_mp_2D_varstar
%
% output_data:
%   op_energy: 1 -> discrete energy at every time step
%   op_web:    1 -> matrices of the time loop in output.web, to export the
%              case to the web page (see write_web_case)
%
% The amplitudes of the mode on both ports at every time step are given in
% output.c_entry (incident and reflected) and output.c_exit (transmitted).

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

    if op_mod ~= 1
        error('solver_waveguide_transient_mp_2D_star: the ports need the modified dual sequence (op_mod = 1)');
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
    % in the averages of the traces and in the upwind penalties, and the trace of H on the ports
    eta = @(x, y, ind) sqrt(c_magn_perm(x, y, ind)./c_elec_perm(x, y, ind));
    [AE, AH, BE, BH] = flux_matrices(spaces, msh, interfaces, ext_boundaries, int_dofs_Xh1_primal, flux, upw_alpha, 'star', eta);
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

    N = max(1, round(time_end/time_step));

    % Initial data at rest. E is at integer times and H is staggered by half a
    % time step
    KD_0 = zeros(numel(int_dofs_Xh1_primal), 1);
    KB_0 = zeros(Xh0_dual.ndof, 1);
    Eh_0 = zeros(numel(int_dofs_Xh1_primal), 1);
    Hh_0 = zeros(Xh0_dual.ndof, 1);

    c_entry = zeros(N+1, 1);
    c_exit  = zeros(N+1, 1);
    c_entry(1) = g_entry'*Eh_0;
    c_exit(1)  = g_exit'*Eh_0;

    if op_energy == 1
        energy = zeros(N+1, 1);
    end

    t_v = zeros(N, 1);

    t_setup = toc(t_setup);

    % Time loop
    for n = 1:N

        tic

        src = u_signal((n-0.5)*time_step)*b;

        KD_1 = KD_0 + time_step*(AH*Hh_0 - (BE + BE_ports)*Eh_0 + src);
        Eh_1 = M1_primal_int \ KD_1;

        KB_1 = KB_0 + time_step*(AE*Eh_1 - BH*Hh_0);
        Hh_1 = M0_dual \ KB_1;

        if op_energy == 1
            energy(n+1) = 0.5*Eh_1'*KD_1 + 0.5*Hh_0'*KB_1;
        end

        c_entry(n+1) = g_entry'*Eh_1;
        c_exit(n+1)  = g_exit'*Eh_1;

        KD_0 = KD_1;
        KB_0 = KB_1;
        Eh_0 = Eh_1;
        Hh_0 = Hh_1;

        t_v(n) = toc;

    end

    output.t_mean   = mean(t_v);
    output.t_median = median(t_v);
    output.t_setup  = t_setup;
    output.t_loop   = sum(t_v);

    output.E_end = zeros(Xh1_primal.ndof, 1);
    output.E_end(int_dofs_Xh1_primal) = Eh_0;
    output.H_end = Hh_0;

    output.tvec    = (0:N)'*time_step;
    output.c_entry = c_entry;
    output.c_exit  = c_exit;

    if op_energy == 1
        output.energy = energy;
    end

    % Matrices of the time loop, with the upwind penalties for upw_alpha = 1
    if op_web == 1
        [~, ~, BE_1, BH_1] = flux_matrices(spaces, msh, interfaces, ext_boundaries, int_dofs_Xh1_primal, 'upwind', 1, 'star', eta);
        output.web = struct('M1_primal', M1_primal_int, 'M0_dual', M0_dual, 'AE', AE, 'AH', AH, ...
            'BE', BE_1, 'BH', BH_1, 'BE_ports', BE_ports, 'b', b, 'g_entry', g_entry, 'g_exit', g_exit, ...
            'int_dofs_Xh1_primal', int_dofs_Xh1_primal);
    end

end
