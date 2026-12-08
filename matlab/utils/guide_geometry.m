function [srf, nsub, ports, len_axis, info] = guide_geometry(params, h)
%
% 2D waveguide of width 1 with a circular bend between two straight feeds, as a
% multipatch NURBS geometry. Each feed has length feed_len and is split in
% n_feed patches, and the bend, of inner radius r_in and angle bend_angle (in
% degrees, counterclockwise), is split in equal patches of at most 90 degrees.
% With bend_angle = 0 the guide is straight, of length 2*feed_len. Optionally,
% the entry feed has one or several irises, with the mesh refined around them
% (see iris_feed_2D), and its own length. In every
% patch the first parametric direction follows the guide and the second one
% goes from the outer wall (v = 0) to the inner wall (v = 1): the Jacobian is
% positive and the interfaces, all across the guide, are conforming.
%
%   [srf, nsub, ports, len_axis] = guide_geometry(params, h)
%
% params: bend_angle, r_in, feed_len, n_feed, and optionally n_cross (elements
%         across the guide, round(1/h) by default) and iris (the parameters of
%         iris_feed_2D, with feed_len the length of the entry feed, or empty for none)
% h:      target element size; every patch has at least two elements in each
%         direction
%
% srf:      array of NURBS structures: entry feed, bend and exit feed
% nsub:     cell array with the number of elements of each patch per direction
% ports:    [patch side] of the entry port (first row) and of the exit port
% len_axis: length of the axis of the guide, from port to port
% info:     implicit, the implicit patches of the locally implicit scheme (the
%           patches of the iris but the feeds, empty without iris), and metal,
%           the rectangles [x0 y0 x1 y1] of the plates of the iris

    bend_angle = params.bend_angle;
    r_in       = params.r_in;
    feed_len   = params.feed_len;
    n_feed     = params.n_feed;

    r_out   = r_in + 1;
    n_cross = max(2, round(1/h));
    if isfield(params, 'n_cross') && ~isempty(params.n_cross)
        n_cross = params.n_cross;
    end
    has_iris = isfield(params, 'iris') && ~isempty(params.iris);
    entry_len = feed_len;
    n_bend  = ceil(bend_angle/90 - 1e-12);
    ang_end = (-90 + bend_angle)*pi/180;

    % Entry feed, along +x and below the centre of the bend, with the iris
    % moved from its own frame
    srf  = [];
    nsub = {};
    info = struct('implicit', [], 'metal', zeros(0, 4));
    if has_iris
        entry_len = params.iris.feed_len;
        [srf_i, nsub, info] = iris_feed_2D(params.iris, h, n_cross);
        nsub_iris = nsub;
        for k = 1:numel(srf_i)
            srf = [srf, nrbtform(srf_i(k), vectrans([-entry_len, -r_out]))]; %#ok<AGROW>
        end
        info.metal = info.metal + [-entry_len, -r_out, -entry_len, -r_out];
    else
        for k = 1:n_feed
            x0 = -feed_len + (k-1)*feed_len/n_feed;
            x1 = -feed_len + k*feed_len/n_feed;
            srf  = [srf, feed_patch([x0, -r_out], [x1, -r_out], [x0, -r_in], [x1, -r_in])]; %#ok<AGROW>
            nsub = [nsub, {[max(2, round(feed_len/n_feed/h)), n_cross]}]; %#ok<AGROW>
        end
    end

    % Bend, as ruled surfaces between the outer and the inner arcs
    for k = 1:n_bend
        a0 = -pi/2 + (k-1)*bend_angle*pi/180/n_bend;
        a1 = -pi/2 + k*bend_angle*pi/180/n_bend;
        arc_out = nrbcirc(r_out, [0 0], a0, a1);
        arc_in  = nrbcirc(r_in,  [0 0], a0, a1);
        srf  = [srf, nrbruled(arc_out, arc_in)];
        nsub = [nsub, {[max(2, round(0.5*(r_in + r_out)*(a1 - a0)/h)), n_cross]}];
    end

    % Exit feed, tangent to the end of the bend
    d = [-sin(ang_end), cos(ang_end)];
    p_out = r_out*[cos(ang_end), sin(ang_end)];
    p_in  = r_in*[cos(ang_end), sin(ang_end)];
    for k = 1:n_feed
        s0 = (k-1)*feed_len/n_feed;
        s1 = k*feed_len/n_feed;
        srf  = [srf, feed_patch(p_out + s0*d, p_out + s1*d, p_in + s0*d, p_in + s1*d)];
        nsub = [nsub, {[max(2, round(feed_len/n_feed/h)), n_cross]}];
    end

    % With the iris, the patches of the bend and of the exit feed are elevated to
    % degree 3 across the guide, as those of the iris, so that the sides of the
    % interfaces have the same control points
    if has_iris
        for k = numel(nsub_iris)+1:numel(srf)
            srf(k) = nrbdegelev(srf(k), [0, 4 - srf(k).order(2)]);
        end
    end

    ports    = [1 1; numel(srf) 2];
    len_axis = entry_len + feed_len + 0.5*(r_in + r_out)*bend_angle*pi/180;

end

function srf = feed_patch(p00, p10, p01, p11)
% Bilinear patch with the corners p(u, v), u along the guide and v across it
    srf = nrb4surf([p00 0], [p10 0], [p01 0], [p11 0]);
end
