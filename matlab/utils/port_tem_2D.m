function [B_ports, f_port, g_port] = port_tem_2D(Xh1_primal, msh, port_bnd, coef)
%
% Matrices and vectors of the TEM mode on the ports of a 2D waveguide, whose
% tangential trace n x E is constant on the port.
%
%   [B_ports, f_port, g_port] = port_tem_2D(Xh1_primal, msh, port_bnd, coef)
%
%   B_ports:   int coef (n x u) (n x v) ds, summed over all the ports
%   f_port{k}: int coef (n x v) ds on the port k
%   g_port{k}: 1/|port| int (n x v) ds on the port k, the mean of n x v
%
% with n x u = n1*u2 - n2*u1 and n the outer normal. port_bnd{k} contains the
% sides of each patch on the port k, as in the output of ext_boundaries_sp, and
% coef is the admittance, a function handle of (x, y, ind).

    nports = numel(port_bnd);
    rows = {};
    cols = {};
    vals = {};
    f_port = cell(1, nports);
    g_port = cell(1, nports);

    for k = 1:nports
        f_port{k} = zeros(Xh1_primal.ndof, 1);
        g_port{k} = zeros(Xh1_primal.ndof, 1);
        port_len = 0;
        for iptc = 1:numel(port_bnd{k})
            for side = port_bnd{k}{iptc}
                msh_bnd    = msh_eval_boundary_side(msh.msh_patch{iptc}, side);
                sp_E_trace = sp_eval_boundary_side(Xh1_primal.sp_patch{iptc}, msh_bnd);
                dofs = Xh1_primal.gnum{iptc}(Xh1_primal.sp_patch{iptc}.boundary(side).dofs);
                dofs = dofs(:);

                x = reshape(msh_bnd.geo_map(1, :, :), msh_bnd.nqn, msh_bnd.nel);
                y = reshape(msh_bnd.geo_map(2, :, :), msh_bnd.nqn, msh_bnd.nel);
                jw = msh_bnd.jacdet .* msh_bnd.quad_weights;
                jw_coef = jw .* coef(x, y, iptc);
                port_len = port_len + sum(jw(:));

                for iel = 1:msh_bnd.nel
                    nsh = sp_E_trace.nsh(iel);
                    conn = sp_E_trace.connectivity(1:nsh, iel);
                    shp = reshape(sp_E_trace.shape_functions(:, :, 1:nsh, iel), 2, msh_bnd.nqn, nsh);
                    normal = reshape(msh_bnd.normal(:, :, iel), 2, msh_bnd.nqn);
                    n_x_shp = normal(1, :).' .* reshape(shp(2, :, :), msh_bnd.nqn, nsh) ...
                            - normal(2, :).' .* reshape(shp(1, :, :), msh_bnd.nqn, nsh);

                    loc = n_x_shp' * (jw_coef(:, iel) .* n_x_shp);
                    [ii, jj] = ndgrid(dofs(conn), dofs(conn));
                    rows{end+1} = ii(:);
                    cols{end+1} = jj(:);
                    vals{end+1} = loc(:);

                    f_port{k}(dofs(conn)) = f_port{k}(dofs(conn)) + n_x_shp' * jw_coef(:, iel);
                    g_port{k}(dofs(conn)) = g_port{k}(dofs(conn)) + n_x_shp' * jw(:, iel);
                end
            end
        end
        g_port{k} = g_port{k} / port_len;
    end

    B_ports = sparse(vertcat(rows{:}), vertcat(cols{:}), vertcat(vals{:}), Xh1_primal.ndof, Xh1_primal.ndof);

end
