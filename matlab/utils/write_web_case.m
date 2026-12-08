function write_web_case(file_name, web, vis, meta, web_star)
%
% Write one case of the web page to a binary file: a uint32 with the length of
% a JSON header, the header, padded with spaces to a multiple of 8 bytes, and
% the arrays, little endian. The header contains meta, the sizes of the
% vectors, the list of arrays with their type, offset (in bytes, from the end
% of the header) and length, the sparse matrices in CSR format (row pointers,
% columns and values, zero based; only the upper triangle of the symmetric mass
% matrices, marked with sym = 1), the univariate Hodge matrices (dense, by
% columns), the visualization data of each patch, for the locally implicit
% scheme the offsets of the dofs of every patch and the partition of the
% patches, and the matrices of the star scheme that differ from those of the
% varstar scheme (star_M1_primal, star_M0_dual and star_AH; star_AE is
% -star_AH').
%
%   write_web_case(file_name, web, vis, meta, web_star)
%
% web:      output.web of solver_waveguide_transient_mp_2D_varstar or of
%           solver_waveguide_li_mp_2D_varstar
% vis:      output of web_vis_data
% meta:     structure with the data of the case, written as is in the header
% web_star: output.web of solver_waveguide_transient_mp_2D_star or of
%           solver_waveguide_li_mp_2D_star, for the same case

    arrays = {};
    hdr = struct();
    hdr.meta = meta;
    hdr.nE = numel(web.int_dofs_Xh1_primal);
    hdr.nH = size(web.D0_dual, 2);
    hdr.nD = size(web.D0_dual, 1);
    hdr.nB = size(web.D1_primal, 1);

    % Sparse matrices and vectors of the time loop, of both schemes, and the
    % symmetric ones by their upper triangle
    names = {'D0_dual', 'M1_dual', 'D1_primal', 'M2_primal', 'AE', 'AH', 'BE', 'BH', 'BE_ports', ...
             'star_M1_primal', 'star_M0_dual', 'star_AH'};
    sym   = {'M1_dual', 'M2_primal', 'star_M1_primal', 'star_M0_dual'};
    for k = 1:numel(names)
        if strncmp(names{k}, 'star_', 5)
            A = web_star.(names{k}(6:end));
        else
            A = web.(names{k});
        end
        op_sym = any(strcmp(names{k}, sym));
        if op_sym
            A = triu(A);
        end
        [col, row, val] = find(A.');
        rowptr = [0; cumsum(accumarray(row(:), 1, [size(A, 1), 1]))];
        hdr.sparse.(names{k}) = struct('nrows', size(A, 1), 'ncols', size(A, 2), 'sym', op_sym);
        arrays(end+1, :) = {[names{k} '.rowptr'], 'int32', rowptr};
        arrays(end+1, :) = {[names{k} '.col'], 'int32', col - 1};
        arrays(end+1, :) = {[names{k} '.val'], 'float64', val};
    end
    arrays(end+1, :) = {'b', 'float64', web.b};
    arrays(end+1, :) = {'g_entry', 'float64', web.g_entry};
    arrays(end+1, :) = {'g_exit', 'float64', web.g_exit};
    arrays(end+1, :) = {'int_dofs_Xh1_primal', 'int32', web.int_dofs_Xh1_primal(:) - 1};

    % Univariate Hodge matrices, patch by patch, component by component and
    % direction by direction, as K = P'*L*U
    names = {'K1_primal', 'K0_dual', 'K1_dual', 'K2_primal'};
    for k = 1:numel(names)
        K_mp = web.(names{k});
        sizes = [];
        vals  = [];
        for iptc = 1:numel(K_mp)
            for icomp = 1:numel(K_mp{iptc})
                for idim = 1:numel(K_mp{iptc}{icomp})
                    [U, L, P] = K_mp{iptc}{icomp}{idim}{:};
                    K = full(P'*L*U);
                    sizes(end+1) = size(K, 1);
                    vals = [vals; K(:)];
                end
            end
        end
        hdr.hodge.(names{k}) = struct('ncomp', cellfun(@numel, K_mp(:)'), 'sizes', sizes);
        arrays(end+1, :) = {names{k}, 'float64', vals};
    end

    % Offsets of the dofs of every patch (zero based, with the number of dofs at
    % the end) and partition of the patches (one based), for the locally implicit scheme
    if isfield(web, 'dofs')
        fld = {'D', 'E', 'B', 'H'};
        for k = 1:numel(fld)
            nd = arrayfun(@(d) numel(d.(fld{k})), web.dofs);
            hdr.patch_dofs.(fld{k}) = [0, cumsum(nd)];
        end
        hdr.part = struct('explicit', {web.part.explicit}, 'implicit', {web.part.implicit}, ...
            'neighbours', {web.part.neighbours});
    end

    % Visualization data of each patch
    for iptc = 1:numel(vis)
        pre = sprintf('vis%d.', iptc-1);
        hdr.vis(iptc).npts = vis(iptc).npts;
        arrays(end+1, :) = {[pre 'xy'], 'float32', vis(iptc).xy(:)};
        arrays(end+1, :) = {[pre 'jac_inv_t'], 'float32', vis(iptc).jac_inv_t(:)};
        fld = {'H', 'E1', 'E2'};
        for k = 1:numel(fld)
            sp = vis(iptc).(fld{k});
            hdr.vis(iptc).(fld{k}) = struct('offset', sp.offset, 'n', sp.n);
            arrays(end+1, :) = {[pre fld{k} '.Bu'], 'float32', sp.Bu(:)};
            arrays(end+1, :) = {[pre fld{k} '.Bv'], 'float32', sp.Bv(:)};
        end
    end

    % Offsets of the arrays, aligned to 8 bytes
    nbytes = struct('int32', 4, 'float32', 4, 'float64', 8);
    offset = 0;
    hdr.arrays = struct('name', {}, 'type', {}, 'offset', {}, 'length', {});
    for k = 1:size(arrays, 1)
        len = numel(arrays{k, 3});
        hdr.arrays(k) = struct('name', arrays{k, 1}, 'type', arrays{k, 2}, 'offset', offset, 'length', len);
        offset = offset + 8*ceil(len*nbytes.(arrays{k, 2})/8);
    end

    txt = unicode2native(jsonencode(hdr), 'UTF-8');
    txt = [txt, repmat(uint8(' '), 1, mod(-(numel(txt) + 4), 8))];

    fid = fopen(file_name, 'w', 'ieee-le');
    fwrite(fid, numel(txt), 'uint32');
    fwrite(fid, txt, 'uint8');
    for k = 1:size(arrays, 1)
        len = numel(arrays{k, 3});
        fwrite(fid, arrays{k, 3}, arrays{k, 2});
        pad = 8*ceil(len*nbytes.(arrays{k, 2})/8) - len*nbytes.(arrays{k, 2});
        fwrite(fid, zeros(1, pad), 'uint8');
    end
    fclose(fid);

end
