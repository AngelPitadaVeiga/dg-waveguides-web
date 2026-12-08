function [srf, nsub, info] = iris_feed_2D(params, h, n_cross)
%
% Straight feed of width 1 and length feed_len with one or several symmetric
% irises: two PEC plates of thickness iris_t that leave a window of width iris_d
% in the middle of the guide, centred at the positions iris_x along the feed,
% with the funnel geometry of the guide with one iris of geopdes_phd
% (experiments/li_iris/iris_funnel_geometry), in the plane. On each side of
% every iris, from the feed to the plate:
%   - trapezoid: from the width of the guide to the window, at iris_c of the plate;
%   - strips(2): between the walls, the trapezoid and the plate;
%   - centre:    the window, from the trapezoid to the plate;
% then the window of the iris, and the feeds of the guide between the irises
% and up to both ends, with elements of size h along the guide. The
% trapezoids begin at iris_b of the plates. The interfaces are conforming: the
% feeds, the trapezoids, the centres and the windows have n_cross elements
% across the guide, the trapezoids and the strips n_trap elements along their
% common side, and the strips and the centres n_strip elements along the
% guide. Every patch is a Bezier patch, with one interval of the knots and
% uniform subdivisions. The elements of the trapezoids and the strips, explicit,
% are uniform, and those of the centres and the windows, implicit, are refined
% across the guide towards the edges of the window: the centres go from the
% uniform elements of the trapezoids to those of the windows, given by the
% cubic map x - k x (1 - x) (1 - 2 x), k = 0.6, whose derivative at the edges is
% 0.4 times the mean one. All the patches have degree 3 across the guide, so
% that the sides of the interfaces have the same control points. The implicit
% patches of the locally implicit scheme are the windows and the centres.
%
% The feed goes from x = 0 to x = feed_len and from y = 0 to y = 1. In every
% patch the first parametric direction follows the guide and the second one
% goes across it, and the Jacobian is positive.
%
%   [srf, nsub, info] = iris_feed_2D(params, h, n_cross)
%
% params:  feed_len, iris_x, iris_d, iris_t, iris_b, iris_c, n_trap, n_strip,
%          n_window
% h:       element size along the feeds
% n_cross: elements across the guide
%
% srf:  array of NURBS structures, from x = 0 to x = feed_len
% nsub: cell array with the number of elements of every patch per direction
% info: implicit, the implicit patches, and metal, the rectangles [x0 y0 x1 y1]
%       of the plates of the irises

    L  = params.feed_len;
    d  = params.iris_d;
    t  = params.iris_t;
    b  = params.iris_b;
    c  = params.iris_c;
    mT = params.n_trap;
    mS = params.n_strip;
    s  = (1 - d)/2;

    % Bezier coefficients of the cubic map across the window and of the identity
    k   = 0.6;
    q3  = [0, (1 - k)/3, (2 + k)/3, 1];
    id3 = (0:3)/3;

    X = {};
    Y = {};
    nel = {};
    implicit = [];
    metal = zeros(0, 4);
    x_end = 0;
    for xc = params.iris_x
        xL = xc - t/2;
        x2 = xL - c;
        x1 = xL - b;

        % Feed up to the iris
        [X{end+1}, Y{end+1}] = ndgrid([x_end, x1], id3); %#ok<AGROW>
        nel{end+1} = [max(2, round((x1 - x_end)/h)), n_cross]; %#ok<AGROW>

        % Left side: trapezoid, strips, centre
        XL = cell(1, 4);
        YL = cell(1, 4);
        XL{1} = [x1; x2] + 0*id3;
        YL{1} = [id3; s + d*id3];
        XL{2} = [x1, x2; xL, xL];
        YL{2} = [0, s; 0, s];
        XL{3} = XL{2}(:, end:-1:1);
        YL{3} = 1 - YL{2}(:, end:-1:1);
        XL{4} = [x2; xL] + 0*id3;
        YL{4} = [s + d*id3; s + d*q3];
        nl = {[mT, n_cross], [mS, mT], [mS, mT], [mS, n_cross]};
        n0 = numel(X);
        X = [X, XL];
        Y = [Y, YL];
        nel = [nel, nl];
        implicit(end+1) = n0 + 4; %#ok<AGROW>

        % Window
        [X{end+1}, Y{end+1}] = ndgrid([xL, xL + t], s + d*q3); %#ok<AGROW>
        nel{end+1} = [params.n_window, n_cross]; %#ok<AGROW>
        implicit(end+1) = numel(X); %#ok<AGROW>

        % Right side, mirrored about the iris, with the direction along the guide
        % reversed to keep the orientation: centre, strips, trapezoid
        for ip = 4:-1:1
            X{end+1} = 2*xc - XL{ip}(end:-1:1, :); %#ok<AGROW>
            Y{end+1} = YL{ip}(end:-1:1, :); %#ok<AGROW>
            nel{end+1} = nl{ip}; %#ok<AGROW>
        end
        implicit(end+1) = numel(X) - 3; %#ok<AGROW>

        metal = [metal; xL, 0, xL + t, s; xL, 1 - s, xL + t, 1]; %#ok<AGROW>
        x_end = 2*xc - x1;
    end

    % Feed after the last iris
    [X{end+1}, Y{end+1}] = ndgrid([x_end, L], id3);
    nel{end+1} = [max(2, round((L - x_end)/h)), n_cross];

    srf = [];
    for ip = 1:numel(X)
        srf = [srf, bezier_patch(X{ip}, Y{ip})]; %#ok<AGROW>
    end
    nsub = nel;
    info.implicit = sort(implicit);
    info.metal = metal;

end

function srf = bezier_patch(X, Y)
% Bezier patch with the control points X(a, b), Y(a, b)
    [n1, n2] = size(X);
    coefs = zeros(4, n1, n2);
    coefs(1, :, :) = X;
    coefs(2, :, :) = Y;
    coefs(4, :, :) = 1;
    srf = nrbmak(coefs, {[zeros(1, n1), ones(1, n1)], [zeros(1, n2), ones(1, n2)]});
end
