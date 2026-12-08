% Cases of the web page with one iris, with a window of width 0.2, in the entry
% feed of the straight guide and of the guides with a bend of 90 and 180
% degrees, for several thicknesses of the plates, element sizes and the degrees
% 2, 3 and 4: the matrices of
% the time loop of the varstar and of the star schemes, with the window of
% every iris and its two neighbours as the implicit patches of the locally
% implicit scheme, the data to plot the fields, the largest stable time step of
% the leapfrog scheme of both for several weights of the upwind penalties (0
% for the centered flux), and that of the locally implicit scheme of both, which
% only has the centered flux, are written to ../../data/case_<id>.bin. The angles
% the degrees and the element sizes of the sweep can be given in the variables
% angles_run, deg_run and h_run before running the script, to split it in
% several MATLAB sessions.

if ~exist('angles_run', 'var')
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
% One iris in the middle of an entry feed of length 4, with a window of width 0.2
r_in     = 1;
feed_len = 4;
n_feed   = 2;
n_cross  = 8;
iris = struct('iris_b', 1, 'iris_c', 0.3, 'n_trap', 6, 'n_strip', 6, 'n_window', 2, ...
    'iris_d', 0.2, 'iris_x', 2, 'feed_len', 4);

% 3) PARAMETERS RELATED TO THE DISCRETIZATION
clear method_data
method_data.op_mod = 1;
method_data.time_step  = 1;
problem_data.time_end  = 1;
n_pts_elem = 4;
upw_alpha  = [0 0.5 1 1.5 2];

% 4) OPTIONS RELATED TO THE SOLVER AND THE OUTPUT
clear output_data
output_data.op_web = 1;
data_folder = fullfile('..', '..', 'data');

% 5) PARAMETERS OF THE SWEEP
angles  = [0 90 180];
degrees = [2 3 4];
h_list  = [1/4 1/8 1/16];
thick   = [0.02 0.05 0.15];
if exist('angles_run', 'var')
    angles  = angles_run;
    degrees = deg_run;
    h_list  = h_run;
end

% 6) SWEEP OVER THE ANGLES, THE DEGREES, THE ELEMENT SIZES AND THE THICKNESSES
for ang = angles
    for deg = degrees
        method_data.degree     = [deg deg];
        method_data.regularity = [deg-1 deg-1];
        method_data.nquad      = [deg+1 deg+1];
        for h = h_list
            for t = thick
                iris.iris_t = t;
                geo_params = struct('bend_angle', ang, 'r_in', r_in, 'feed_len', feed_len, 'n_feed', n_feed, ...
                    'n_cross', n_cross, 'iris', iris);
                [srf, nsub, ports, len_axis, info] = guide_geometry(geo_params, h);
                problem_data.geo_name   = srf;
                problem_data.entry_port = ports(1, :);
                problem_data.exit_port  = ports(2, :);
                method_data.nsub = nsub;
                method_data.implicit_patches = info.implicit;

                [geometry, ~, spaces, output] = solver_waveguide_li_mp_2D_varstar(problem_data, method_data, output_data);
                [~, ~, ~, output_star] = solver_waveguide_li_mp_2D_star(problem_data, method_data, output_data);
                vis = web_vis_data(geometry, spaces, nsub, n_pts_elem);
                part_lf = struct('explicit', 1:numel(geometry), 'implicit', [], 'neighbours', []);
                web_s   = output_star.web;
                dt_max         = max_time_step_li_varstar(output.web, part_lf, upw_alpha, 1e-3);
                dt_max_li      = max_time_step_li_varstar(output.web, output.web.part, 0, 0.01);
                dt_max_star    = max_time_step_li_star(web_s, web_s.dofs, part_lf, upw_alpha, 1e-3);
                dt_max_li_star = max_time_step_li_star(web_s, web_s.dofs, web_s.part, 0, 0.01);

                id = sprintf('a%03d_r%g_h%d_p%d_t%02d', ang, r_in, round(1/h), deg, round(100*t));
                meta = struct('id', id, 'angle', ang, 'r_in', r_in, 'h', h, 'deg', deg, 'feed_len', feed_len, ...
                    'len_axis', len_axis, 'iris_d', iris.iris_d, 'iris_t', t, 'upw_alpha', upw_alpha, ...
                    'dt_max', dt_max, 'dt_max_li', dt_max_li, 'dt_max_star', dt_max_star, ...
                    'dt_max_li_star', dt_max_li_star, 'npatch', numel(geometry), ...
                    'implicit', info.implicit, 'metal', info.metal);
                file_name = sprintf('case_%s.bin', id);
                write_web_case(fullfile(data_folder, file_name), output.web, vis, meta, web_s);

                finfo = dir(fullfile(data_folder, file_name));
                fprintf('%-30s nE = %5d, nH = %5d, dt_max = %s, dt_max_li = %.4f, dt_max_star = %s, dt_max_li_star = %.4f, %7.1f kB\n', ...
                    id, numel(output.web.int_dofs_Xh1_primal), size(output.web.D0_dual, 2), sprintf('%.4f ', dt_max), ...
                    dt_max_li, sprintf('%.4f ', dt_max_star), dt_max_li_star, finfo.bytes/1024);
            end
        end
    end
end
