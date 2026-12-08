function vis = web_vis_data(geometry, spaces, nsub, n_pts_elem)
%
% Data to evaluate E (primal 1-form) and H (dual 0-form) on a uniform grid of
% each patch in the web page: the physical points, the inverse transpose of the
% Jacobian (E = DF^{-T} E_hat) and the univariate matrices of the B-splines of
% H and of both components of E at the parametric points. The fields are
% evaluated patch by patch as B_u * C * B_v', with C the coefficients of the
% patch reshaped to the tensor product.
%
%   vis = web_vis_data(geometry, spaces, nsub, n_pts_elem)
%
% nsub:       cell array with the subdivisions of every interval of the knots of
%             each patch per direction
% n_pts_elem: points per element and direction (the grid includes the breaks)
%
% vis(iptc): npts, xy [2 x npts], jac_inv_t [4 x npts] ordered as
%   (11, 21, 12, 22), H and E1, E2 structures with the offset of the patch in
%   the global vector, the number of functions per direction n and the
%   univariate matrices Bu, Bv. The global vectors are the concatenation of the
%   patches, without continuity.

    Xh0_dual   = spaces.Xh0_dual;
    Xh1_primal = spaces.Xh1_primal;
    npatch = numel(geometry);

    vis = struct([]);
    offset_H = 0;
    offset_E = 0;
    for iptc = 1:npatch
        if ~isequal(Xh0_dual.gnum{iptc}(:)', offset_H + (1:Xh0_dual.ndof_per_patch(iptc))) || ...
           ~isequal(Xh1_primal.gnum{iptc}(:)', offset_E + (1:Xh1_primal.ndof_per_patch(iptc)))
            error('web_vis_data: the global numbering is not the concatenation of the patches');
        end

        % Uniform parametric grid, including the breaks of the elements, which
        % are uniform: nsub subdivisions of every interval of the knots of the geometry
        pts = cell(1, 2);
        for idim = 1:2
            nel = nsub{iptc}(idim)*(numel(unique(geometry(iptc).nurbs.knots{idim})) - 1);
            pts{idim} = linspace(0, 1, n_pts_elem*nel + 1);
        end
        npts = [numel(pts{1}), numel(pts{2})];

        % Physical points and inverse transpose of the Jacobian
        nrb  = geometry(iptc).nurbs;
        dnrb = nrbderiv(nrb);
        [xyz, jac] = nrbdeval(nrb, dnrb, pts);
        x   = reshape(xyz(1, :, :), 1, []);
        y   = reshape(xyz(2, :, :), 1, []);
        xu  = reshape(jac{1}(1, :, :), 1, []);
        yu  = reshape(jac{1}(2, :, :), 1, []);
        xv  = reshape(jac{2}(1, :, :), 1, []);
        yv  = reshape(jac{2}(2, :, :), 1, []);
        det = xu.*yv - xv.*yu;

        vis(iptc).npts = npts;
        vis(iptc).xy   = [x; y];
        vis(iptc).jac_inv_t = [yv; -xv; -yu; xu] ./ det;

        % Univariate B-splines of H and of both components of E
        sp_H = Xh0_dual.sp_patch{iptc};
        vis(iptc).H = univariate_eval(sp_H.knots, sp_H.degree, pts, offset_H);
        sp_E = Xh1_primal.sp_patch{iptc};
        vis(iptc).E1 = univariate_eval(sp_E.scalar_spaces{1}.knots, sp_E.scalar_spaces{1}.degree, pts, offset_E);
        vis(iptc).E2 = univariate_eval(sp_E.scalar_spaces{2}.knots, sp_E.scalar_spaces{2}.degree, pts, ...
            offset_E + sp_E.scalar_spaces{1}.ndof);

        offset_H = offset_H + Xh0_dual.ndof_per_patch(iptc);
        offset_E = offset_E + Xh1_primal.ndof_per_patch(iptc);
    end

end

function sp = univariate_eval(knots, degree, pts, offset)
% Dense matrices of the univariate B-splines at the points of each direction
    sp.offset = offset;
    sp.n = zeros(1, 2);
    B = cell(1, 2);
    for idim = 1:2
        knt = knots{idim};
        p   = degree(idim);
        n   = numel(knt) - p - 1;
        s   = findspan(n-1, p, pts{idim}, knt);
        N   = basisfun(s, pts{idim}, p, knt);
        B{idim} = zeros(numel(pts{idim}), n);
        for ipt = 1:numel(pts{idim})
            B{idim}(ipt, s(ipt)-p+1:s(ipt)+1) = N(ipt, :);
        end
        sp.n(idim) = n;
    end
    sp.Bu = B{1};
    sp.Bv = B{2};
end
