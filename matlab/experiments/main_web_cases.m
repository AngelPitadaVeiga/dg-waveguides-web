% Cases of the web page: straight guide and guides with a bend of several angles
% and inner radii. For each case the matrices of the time loop of the varstar
% scheme, the data to plot the fields and the largest stable time step for
% several weights of the upwind penalties (0 for the centered flux) are
% written to ../../data/case_<id>.bin, and the list of the cases to
% ../../data/cases.json.

clear
clc
close all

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
% Straight guide with every mesh and degree, and bends with the default ones
h_straight   = [1/2 1/4 1/8];
deg_straight = [2 3];
angles = 10:10:180;
radii  = [0.25 1 2];
h_def   = 1/4;
deg_def = 3;

list = struct('angle', {}, 'r_in', {}, 'h', {}, 'deg', {});
for h = h_straight
    for deg = deg_straight
        list(end+1) = struct('angle', 0, 'r_in', radii(2), 'h', h, 'deg', deg);
    end
end
for r_in = radii
    for ang = angles
        list(end+1) = struct('angle', ang, 'r_in', r_in, 'h', h_def, 'deg', deg_def);
    end
end

% 6) SWEEP OVER THE CASES
index = struct('id', {}, 'file', {}, 'angle', {}, 'r_in', {}, 'h', {}, 'deg', {}, 'bytes', {});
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

    [geometry, ~, spaces, output] = solver_waveguide_transient_mp_2D_varstar(problem_data, method_data, output_data);
    vis = web_vis_data(geometry, spaces, nsub, n_pts_elem);
    dt_max = max_time_step_varstar(output.web, upw_alpha);

    id = sprintf('a%03d_r%g_h%d_p%d', c.angle, c.r_in, round(1/c.h), c.deg);
    meta = struct('id', id, 'angle', c.angle, 'r_in', c.r_in, 'h', c.h, 'deg', c.deg, ...
        'feed_len', feed_len, 'len_axis', len_axis, 'upw_alpha', upw_alpha, 'dt_max', dt_max, 'npatch', numel(geometry));
    file_name = sprintf('case_%s.bin', id);
    write_web_case(fullfile(data_folder, file_name), output.web, vis, meta);

    finfo = dir(fullfile(data_folder, file_name));
    index(end+1) = struct('id', id, 'file', file_name, 'angle', c.angle, 'r_in', c.r_in, ...
        'h', c.h, 'deg', c.deg, 'bytes', finfo.bytes);
    fprintf('%-20s nE = %5d, nH = %5d, dt_max = %s, %7.1f kB\n', id, numel(output.web.int_dofs_Xh1_primal), ...
        size(output.web.D0_dual, 2), sprintf('%.4f ', dt_max), finfo.bytes/1024);
end

% 7) SAVE OUTPUTS
fid = fopen(fullfile(data_folder, 'cases.json'), 'w');
fprintf(fid, '%s', jsonencode(struct('feed_len', feed_len, 'cases', index), 'PrettyPrint', true));
fclose(fid);
