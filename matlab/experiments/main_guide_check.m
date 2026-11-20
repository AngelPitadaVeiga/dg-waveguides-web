% Check of the 2D waveguide solver with TEM ports: a modulated gaussian pulse
% crosses a straight guide and a guide with a bend. In the straight guide the
% transmitted amplitude must be the incident one delayed by the length of the
% guide, without reflection; in both guides the energy must be bounded. The
% errors and the energies are printed for the centered and the upwind fluxes.

clear
clc
close all

% 1) PHYSICAL DATA OF THE PROBLEM
clear problem_data
problem_data.c_elec_perm = @(x, y, ind) ones(size(x));
problem_data.c_magn_perm = @(x, y, ind) ones(size(x));

% 2) INCIDENT SIGNAL
% Modulated gaussian pulse of angular frequency omega and width sigma, centred at t0
omega = 2;
sigma = 2;
t0    = 4*sigma;
problem_data.u_signal = @(t) sin(omega*(t - t0)).*exp(-((t - t0)/sigma).^2);

% 3) PARAMETERS RELATED TO THE DISCRETIZATION
geo_params = struct('bend_angle', 0, 'r_in', 1, 'feed_len', 4, 'n_feed', 2);
h = 1/4;

clear method_data
method_data.degree     = [3 3];
method_data.regularity = [2 2];
method_data.nquad      = [4 4];
method_data.op_mod     = 1;
method_data.time_step  = 0.01;

% 4) OPTIONS RELATED TO THE SOLVER AND THE OUTPUT
clear output_data
output_data.op_energy = 1;

% 5) PARAMETERS OF THE SWEEP
angles = [0 90];
fluxes = {'centered', 'upwind'};

% 6) SWEEP OVER THE GEOMETRIES AND THE FLUXES
for ia = 1:numel(angles)
    geo_params.bend_angle = angles(ia);
    [srf, nsub, ports, len_axis] = guide_geometry(geo_params, h);
    problem_data.geo_name   = srf;
    problem_data.entry_port = ports(1, :);
    problem_data.exit_port  = ports(2, :);
    problem_data.time_end   = 2*t0 + len_axis + 4;
    method_data.nsub = nsub;

    for iflux = 1:numel(fluxes)
        method_data.flux = fluxes{iflux};
        [~, ~, ~, output] = solver_waveguide_transient_mp_2D_varstar(problem_data, method_data, output_data);

        t = output.tvec;
        u_inc  = problem_data.u_signal(t);
        refl   = output.c_entry - u_inc;
        u_exit = problem_data.u_signal(t - len_axis);
        fprintf('angle %3d, %-8s: max|u| %.4f, max|refl| %.2e, max|exit| %.4f, err exit %.2e, max energy %.4f, final energy %.2e, t_mean %.2e\n', ...
            angles(ia), fluxes{iflux}, max(abs(u_inc)), max(abs(refl)), max(abs(output.c_exit)), ...
            max(abs(output.c_exit - u_exit)), max(output.energy), output.energy(end), output.t_mean);
    end
end
