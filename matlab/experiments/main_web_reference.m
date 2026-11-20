% Reference solution for the check of the web page (../../tests/check.html):
% the guide with a bend of 90 degrees of the catalog, the upwind flux with
% upw_alpha = 0.7 and a modulated gaussian pulse, computed with
% solver_waveguide_transient_mp_2D_varstar. The amplitudes on the ports, the
% energy and the final fields are written to ../../tests/reference.json.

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
method_data.flux      = 'upwind';
method_data.upw_alpha = 0.7;

clear output_data
output_data.op_energy = 1;

% 6) SOLUTION
[~, ~, ~, output] = solver_waveguide_transient_mp_2D_varstar(problem_data, method_data, output_data);

% 7) SAVE OUTPUTS
ref = struct('case_file', 'case_a090_r1_h4_p3.bin', 'omega', omega, 'sigma', sigma, 't0', t0, ...
    'time_step', method_data.time_step, 'n_steps', numel(output.tvec) - 1, ...
    'flux', method_data.flux, 'upw_alpha', method_data.upw_alpha, ...
    'c_entry', output.c_entry, 'c_exit', output.c_exit, 'energy', output.energy, ...
    'E_end', output.E_end, 'H_end', output.H_end);
fid = fopen(fullfile('..', '..', 'tests', 'reference.json'), 'w');
fprintf(fid, '%s', jsonencode(ref));
fclose(fid);
fprintf('max |c_exit| = %.6f, final energy = %.6e\n', max(abs(output.c_exit)), output.energy(end));
