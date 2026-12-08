% Reference solutions for the check of the web page (../../tests/check.html),
% for both discretizations of the Hodge operators, varstar and star, with a
% modulated gaussian pulse: the guide with a bend of 90 degrees of the catalog,
% computed with the leapfrog scheme of solver_waveguide_transient_mp_2D_<hodge>
% with the upwind flux with upw_alpha = 0.7, and the straight guide with an
% iris with a window of width 0.4, computed with the locally implicit scheme of
% solver_waveguide_li_mp_2D_<hodge>, with the centered flux, the only one of
% the locally implicit scheme. The amplitudes on the ports, the energy and the
% final fields are written to ../../tests/reference_<scheme>_<hodge>.json.

clear
clc
close all

% 1) PHYSICAL DATA OF THE PROBLEM
clear problem_data
problem_data.c_elec_perm = @(x, y, ind) ones(size(x));
problem_data.c_magn_perm = @(x, y, ind) ones(size(x));

% 2) INCIDENT SIGNAL
% Modulated gaussian pulse of angular frequency omega and width sigma, centred at t0
omega = 1.5;
sigma = 3;
t0    = 12;
problem_data.u_signal = @(t) sin(omega*(t - t0)).*exp(-((t - t0)/sigma).^2);

% 3) PARAMETERS RELATED TO THE DISCRETIZATION
geo_params = struct('bend_angle', 90, 'r_in', 1, 'feed_len', 4, 'n_feed', 2);
h   = 1/4;
deg = 3;
[srf, nsub, ports] = guide_geometry(geo_params, h);
problem_data.geo_name   = srf;
problem_data.entry_port = ports(1, :);
problem_data.exit_port  = ports(2, :);

clear method_data
method_data.degree     = [deg deg];
method_data.regularity = [deg-1 deg-1];
method_data.nquad      = [deg+1 deg+1];
method_data.nsub       = nsub;
method_data.op_mod     = 1;
method_data.time_step  = 0.025;
problem_data.time_end  = 40;

% 4) OPTIONS RELATED TO THE SOLVER AND THE OUTPUT
clear output_data
output_data.op_energy = 1;

% 5) PARAMETERS OF THE SWEEP
hodges = {'varstar', 'star'};

% Straight guide with one iris, for the locally implicit scheme
iris = struct('iris_d', 0.4, 'iris_t', 0.02, 'iris_x', 2, 'feed_len', 4, 'iris_b', 1, 'iris_c', 0.3, ...
    'n_trap', 6, 'n_strip', 6, 'n_window', 2);
geo_iris = struct('bend_angle', 0, 'r_in', 1, 'feed_len', 4, 'n_feed', 2, 'n_cross', 8, 'iris', iris);
[srf_iris, nsub_iris, ports_iris, ~, info_iris] = guide_geometry(geo_iris, h);

% 6) SWEEP OVER THE DISCRETIZATIONS OF THE HODGE OPERATORS
for ih = 1:numel(hodges)
    hodge = hodges{ih};

    % Leapfrog scheme: guide with a bend of 90 degrees, upwind flux
    problem_data.geo_name   = srf;
    problem_data.entry_port = ports(1, :);
    problem_data.exit_port  = ports(2, :);
    problem_data.time_end   = 40;
    method_data.nsub        = nsub;
    method_data.time_step   = 0.025;
    method_data.flux        = 'upwind';
    method_data.upw_alpha   = 0.7;
    method_data.implicit_patches = [];

    [~, ~, ~, output] = feval(['solver_waveguide_transient_mp_2D_' hodge], problem_data, method_data, output_data);
    write_reference(sprintf('reference_leapfrog_%s.json', hodge), 'case_a090_r1_h4_p3.bin', 'leapfrog', hodge, ...
        method_data, omega, sigma, t0, output);

    % Locally implicit scheme: straight guide with one iris, centered flux
    problem_data.geo_name   = srf_iris;
    problem_data.entry_port = ports_iris(1, :);
    problem_data.exit_port  = ports_iris(2, :);
    problem_data.time_end   = 30;
    method_data.nsub        = nsub_iris;
    method_data.time_step   = 0.004;
    method_data.flux        = 'centered';
    method_data.upw_alpha   = 0;
    method_data.implicit_patches = info_iris.implicit;
    method_data.cg_tol      = 1e-12;

    [~, ~, ~, output] = feval(['solver_waveguide_li_mp_2D_' hodge], problem_data, method_data, output_data);
    write_reference(sprintf('reference_li_%s.json', hodge), 'case_a000_r1_h4_p3_n1_t02_d40.bin', 'li', hodge, ...
        method_data, omega, sigma, t0, output);
    fprintf('%s: mean CG iterations of the locally implicit scheme %.1f\n', hodge, mean(output.iter_cg));
end

% 7) SAVE OUTPUTS
function write_reference(file_name, case_file, scheme, hodge, method_data, omega, sigma, t0, output)
% Reference solution of one case, in ../../tests
    ref = struct('case_file', case_file, 'scheme', scheme, 'hodge', hodge, 'cg_tol', 1e-12, ...
        'omega', omega, 'sigma', sigma, 't0', t0, 'time_step', method_data.time_step, ...
        'n_steps', numel(output.tvec) - 1, 'flux', method_data.flux, 'upw_alpha', method_data.upw_alpha, ...
        'c_entry', output.c_entry, 'c_exit', output.c_exit, 'energy', output.energy, ...
        'E_end', output.E_end, 'H_end', output.H_end);
    fid = fopen(fullfile('..', '..', 'tests', file_name), 'w');
    fprintf(fid, '%s', jsonencode(ref));
    fclose(fid);
    fprintf('%-30s max |c_exit| = %.6f, final energy = %.6e\n', file_name, max(abs(output.c_exit)), output.energy(end));
end
