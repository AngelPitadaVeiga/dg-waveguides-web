% Cases of the web page: straight guide and guides with a bend of several angles
% and inner radii, with the element sizes 1/4, 1/8 and 1/16 and the degrees 2,
% 3 and 4. For each case the matrices of
% the time loop of the varstar and of the star schemes, the data to plot the
% fields and the largest stable time step of both schemes for several weights
% of the upwind penalties (0 for the centered flux), from the spectral radius of
% the step with h = 1/4 and from the growth of the energy with h = 1/8 and 1/16,
% larger, are written to
% ../../data/case_<id>.bin. The degrees, the inner radii, the element sizes and
% the angles of the sweep can be given in the variables deg_run, radii_run,
% h_run and angles_run before running the script, to split it in several MATLAB sessions; the straight guide
% goes with the radius 1.

if ~exist('deg_run', 'var')
    clear
    clc
    close all
end

% 1) PHYSICAL DATA OF THE PROBLEM
clear problem_data
problem_data.c_elec_perm = @(x, y, ind) ones(size(x));
problem_data.c_magn_perm = @(x, y, ind) ones(size(x));
problem_data.u_signal    = @(t) zeros(size(t));

% 2) GEOMETRY OF THE GUIDES
feed_len = 4;
n_feed   = 2;

% 3) PARAMETERS RELATED TO THE DISCRETIZATION
clear method_data
method_data.op_mod = 1;
n_pts_elem = 4;
upw_alpha  = [0 0.25 0.5 0.75 1 1.5 2];

% 4) OPTIONS RELATED TO THE SOLVER AND THE OUTPUT
clear output_data
output_data.op_web = 1;
data_folder = fullfile('..', '..', 'data');

% 5) PARAMETERS OF THE SWEEP
% Straight guide and bends with every element size and degree
h_list  = [1/4 1/8 1/16];
degrees = [2 3 4];
angles  = 45:45:180;
radii   = [0.25 1 2];
h_spectral = 1/4;
if exist('deg_run', 'var')
    degrees = deg_run;
    radii   = radii_run;
    h_list  = h_run;
    angles  = angles_run;
end

list = struct('angle', {}, 'r_in', {}, 'h', {}, 'deg', {});
for deg = degrees
    for h = h_list
        if any(radii == 1)
            list(end+1) = struct('angle', 0, 'r_in', 1, 'h', h, 'deg', deg);
        end
        for r_in = radii
            for ang = angles
                list(end+1) = struct('angle', ang, 'r_in', r_in, 'h', h, 'deg', deg);
            end
        end
    end
end

% 6) SWEEP OVER THE CASES
for icase = 1:numel(list)
    c = list(icase);
    geo_params = struct('bend_angle', c.angle, 'r_in', c.r_in, 'feed_len', feed_len, 'n_feed', n_feed);
    [srf, nsub, ports, len_axis] = guide_geometry(geo_params, c.h);
    problem_data.geo_name   = srf;
    problem_data.entry_port = ports(1, :);
    problem_data.exit_port  = ports(2, :);

    method_data.degree     = [c.deg c.deg];
    method_data.regularity = [c.deg-1 c.deg-1];
    method_data.nquad      = [c.deg+1 c.deg+1];
    method_data.nsub       = nsub;
    method_data.time_step  = 1;
    problem_data.time_end  = 1;

    if ismember(c.h, h_spectral)
        [geometry, ~, spaces, output] = solver_waveguide_transient_mp_2D_varstar(problem_data, method_data, output_data);
        [~, ~, ~, output_star] = solver_waveguide_transient_mp_2D_star(problem_data, method_data, output_data);
        dt_max      = max_time_step_varstar(output.web, upw_alpha);
        dt_max_star = max_time_step_star(output_star.web, upw_alpha);
    else
        % Locally implicit solvers without implicit patches, the leapfrog scheme
        [geometry, ~, spaces, output] = solver_waveguide_li_mp_2D_varstar(problem_data, method_data, output_data);
        [~, ~, ~, output_star] = solver_waveguide_li_mp_2D_star(problem_data, method_data, output_data);
        web_s       = output_star.web;
        dt_max      = max_time_step_li_varstar(output.web, output.web.part, upw_alpha, 0.01);
        dt_max_star = max_time_step_li_star(web_s, web_s.dofs, web_s.part, upw_alpha, 0.01);
    end
    vis = web_vis_data(geometry, spaces, nsub, n_pts_elem);

    id = sprintf('a%03d_r%g_h%d_p%d', c.angle, c.r_in, round(1/c.h), c.deg);
    meta = struct('id', id, 'angle', c.angle, 'r_in', c.r_in, 'h', c.h, 'deg', c.deg, ...
        'feed_len', feed_len, 'len_axis', len_axis, 'upw_alpha', upw_alpha, 'dt_max', dt_max, 'dt_max_star', dt_max_star, 'npatch', numel(geometry));
    file_name = sprintf('case_%s.bin', id);
    write_web_case(fullfile(data_folder, file_name), output.web, vis, meta, output_star.web);

    finfo = dir(fullfile(data_folder, file_name));
    fprintf('%-20s nE = %5d, nH = %5d, dt_max = %s, dt_max_star = %s, %7.1f kB\n', id, numel(output.web.int_dofs_Xh1_primal), ...
        size(output.web.D0_dual, 2), sprintf('%.4f ', dt_max), sprintf('%.4f ', dt_max_star), finfo.bytes/1024);
end
