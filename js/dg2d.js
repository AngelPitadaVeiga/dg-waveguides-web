// Leapfrog and locally implicit DG schemes for 2D waveguides, with the varstar
// and the star discretizations of the Hodge operators: the time loops of
// solver_waveguide_transient_mp_2D_<hodge> and solver_waveguide_li_mp_2D_<hodge>
// (matlab/solvers), with the matrices of each case assembled in MATLAB and
// written by write_web_case (matlab/utils).
//
// E is a primal 1-form, H a dual 0-form, D a dual 1-form and B a primal 2-form.
// E and D are at integer times, H and B are staggered by half a time step (in
// the locally implicit scheme, only in the explicit patches). The star scheme
// has only E and H, and inverts the mass matrices M1_primal and M0_dual at
// every step, as backslash in MATLAB: Gaussian elimination of each of their
// blocks, with a fill reducing ordering, at every solution.

'use strict';

// Reading of a case ----------------------------------------------------------

// Parse the binary file of a case: uint32 length of the JSON header, header,
// and arrays aligned to 8 bytes, little endian
export function parseCase(buffer) {
    const view   = new DataView(buffer);
    const hlen   = view.getUint32(0, true);
    const header = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 4, hlen)));
    const start  = 4 + hlen;

    const arrays = {};
    for (const a of header.arrays) {
        const ctor = { int32: Int32Array, float32: Float32Array, float64: Float64Array }[a.type];
        arrays[a.name] = new ctor(buffer, start + a.offset, a.length);
    }

    const cs = { meta: header.meta, nE: header.nE, nH: header.nH, nD: header.nD, nB: header.nB };

    // Sparse matrices in CSR format, the symmetric ones from their upper
    // triangle, and star_AE = -star_AH'
    for (const name of Object.keys(header.sparse)) {
        const s = header.sparse[name];
        const A = {
            nrows:  s.nrows,
            ncols:  s.ncols,
            rowptr: arrays[name + '.rowptr'],
            col:    arrays[name + '.col'],
            val:    arrays[name + '.val'],
        };
        cs[name] = s.sym ? csrTranspose(A, 1, true) : A;
    }
    cs.star_AE = csrTranspose(cs.star_AH, -1);
    cs.M1 = massSetup(cs.star_M1_primal);
    cs.M0 = massSetup(cs.star_M0_dual);
    cs.b       = arrays['b'];
    cs.g_entry = arrays['g_entry'];
    cs.g_exit  = arrays['g_exit'];
    cs.int_dofs_Xh1_primal = arrays['int_dofs_Xh1_primal'];

    // Tensor product Hodge matrices
    for (const name of Object.keys(header.hodge)) {
        cs[name] = hodgeSetup(header.hodge[name], arrays[name]);
    }

    // Offsets of the dofs of every patch and partition of the patches of the
    // locally implicit scheme (zero based). D and E, and B and H, share the offsets
    if (header.patch_dofs) {
        const pd = header.patch_dofs;
        cs.patchDofs = { D: toArray(pd.D), B: toArray(pd.B) };
        if (toArray(pd.E).some((v, k) => v !== cs.patchDofs.D[k]) || toArray(pd.H).some((v, k) => v !== cs.patchDofs.B[k])) {
            throw new Error('parseCase: different offsets of D and E, or of B and H');
        }
        const ids = (x) => (x === undefined || x === null ? [] : toArray(x)).map((p) => p - 1);
        cs.part = { explicit: ids(header.part.explicit), implicit: ids(header.part.implicit), neighbours: ids(header.part.neighbours) };
    }

    // Visualization data of each patch
    cs.vis = toArray(header.vis).map((v, iptc) => {
        const pre = 'vis' + iptc + '.';
        const out = { npts: v.npts, xy: arrays[pre + 'xy'], jac_inv_t: arrays[pre + 'jac_inv_t'] };
        for (const f of ['H', 'E1', 'E2']) {
            out[f] = { offset: v[f].offset, n: v[f].n, Bu: arrays[pre + f + '.Bu'], Bv: arrays[pre + f + '.Bv'] };
        }
        return out;
    });
    cs.nE_full = cs.vis.reduce((s, v) => s + v.E1.n[0]*v.E1.n[1] + v.E2.n[0]*v.E2.n[1], 0);

    return cs;
}

export async function loadCase(url) {
    // Revalidated with the server, so that a case regenerated in MATLAB is not taken from the cache
    const response = await fetch(url, { cache: 'no-cache' });
    if (!response.ok) {
        throw new Error('loadCase: ' + url + ' ' + response.status);
    }
    return parseCase(await response.arrayBuffer());
}

function toArray(x) {
    return Array.isArray(x) ? x : [x];
}

// Sparse and dense linear algebra --------------------------------------------

// s*A', or with sym = true the symmetric matrix with upper triangle A, with the
// columns of every row sorted
function csrTranspose(A, s = 1, sym = false) {
    const { nrows, rowptr, col, val } = A;
    const n = sym ? nrows : A.ncols;
    const ptr = new Int32Array(n + 1);
    for (let i = 0; i < nrows; i++) {
        for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
            ptr[col[k] + 1]++;
            if (sym && col[k] !== i) {
                ptr[i + 1]++;
            }
        }
    }
    for (let i = 0; i < n; i++) {
        ptr[i+1] += ptr[i];
    }
    const next = ptr.slice(0, n);
    const C = new Int32Array(ptr[n]);
    const V = new Float64Array(ptr[n]);
    // Transposed entries first (lower triangle and diagonal), then the upper triangle
    for (let i = 0; i < nrows; i++) {
        for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
            const j = col[k];
            C[next[j]] = i;
            V[next[j]++] = s*val[k];
        }
    }
    if (sym) {
        for (let i = 0; i < nrows; i++) {
            for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
                if (col[k] !== i) {
                    C[next[i]] = col[k];
                    V[next[i]++] = val[k];
                }
            }
        }
    }
    return { nrows: n, ncols: nrows, rowptr: ptr, col: C, val: V };
}

// y = A*x (or y += s*A*x with add = true)
export function csrMul(A, x, y, s = 1, add = false) {
    const { nrows, rowptr, col, val } = A;
    for (let i = 0; i < nrows; i++) {
        let sum = 0;
        for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
            sum += val[k]*x[col[k]];
        }
        y[i] = add ? y[i] + s*sum : s*sum;
    }
    return y;
}

// The same for the rows in the ranges [r0, r1), and only with the columns c
// with mask[c] = 1 if a mask is given
function csrRows(A, x, y, ranges, s = 1, add = false, mask = null) {
    const { rowptr, col, val } = A;
    for (const [r0, r1] of ranges) {
        for (let i = r0; i < r1; i++) {
            let sum = 0;
            if (mask === null) {
                for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
                    sum += val[k]*x[col[k]];
                }
            } else {
                for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
                    if (mask[col[k]]) {
                        sum += val[k]*x[col[k]];
                    }
                }
            }
            y[i] = add ? y[i] + s*sum : s*sum;
        }
    }
    return y;
}

export function dot(x, y) {
    let s = 0;
    for (let i = 0; i < x.length; i++) {
        s += x[i]*y[i];
    }
    return s;
}

// LU factorization with partial pivoting of a dense matrix stored by columns
function luFactor(K, n) {
    const A   = Float64Array.from(K);
    const piv = new Int32Array(n);
    for (let k = 0; k < n; k++) {
        let p = k;
        let amax = Math.abs(A[k + n*k]);
        for (let i = k+1; i < n; i++) {
            const a = Math.abs(A[i + n*k]);
            if (a > amax) {
                amax = a;
                p = i;
            }
        }
        piv[k] = p;
        if (p !== k) {
            for (let j = 0; j < n; j++) {
                const t = A[k + n*j];
                A[k + n*j] = A[p + n*j];
                A[p + n*j] = t;
            }
        }
        const akk = A[k + n*k];
        for (let i = k+1; i < n; i++) {
            A[i + n*k] /= akk;
        }
        for (let j = k+1; j < n; j++) {
            const akj = A[k + n*j];
            if (akj !== 0) {
                for (let i = k+1; i < n; i++) {
                    A[i + n*j] -= A[i + n*k]*akj;
                }
            }
        }
    }
    return { n, A, piv };
}

// Solve K x = b in place, with the LU factorization of K
function luSolve(lu, x) {
    const { n, A, piv } = lu;
    for (let k = 0; k < n; k++) {
        const p = piv[k];
        if (p !== k) {
            const t = x[k];
            x[k] = x[p];
            x[p] = t;
        }
    }
    for (let i = 1; i < n; i++) {
        let s = x[i];
        for (let j = 0; j < i; j++) {
            s -= A[i + n*j]*x[j];
        }
        x[i] = s;
    }
    for (let i = n-1; i >= 0; i--) {
        let s = x[i];
        for (let j = i+1; j < n; j++) {
            s -= A[i + n*j]*x[j];
        }
        x[i] = s/A[i + n*i];
    }
}

// Mass matrices of the star scheme ------------------------------------------

// Reverse Cuthill-McKee ordering of the rows [b0, b1) of a symmetric matrix
// without coupling to the other rows
function rcmOrder(A, b0, b1) {
    const { rowptr, col } = A;
    const deg = (i) => rowptr[i+1] - rowptr[i];
    const visited = new Uint8Array(b1 - b0);
    const order = [];
    while (order.length < b1 - b0) {
        // Each connected component from its row of least degree
        let s = -1;
        for (let i = b0; i < b1; i++) {
            if (!visited[i - b0] && (s < 0 || deg(i) < deg(s))) {
                s = i;
            }
        }
        visited[s - b0] = 1;
        order.push(s);
        for (let h = order.length - 1; h < order.length; h++) {
            const next = [];
            for (let k = rowptr[order[h]]; k < rowptr[order[h]+1]; k++) {
                if (!visited[col[k] - b0]) {
                    visited[col[k] - b0] = 1;
                    next.push(col[k]);
                }
            }
            next.sort((a, b) => deg(a) - deg(b));
            order.push(...next);
        }
    }
    return order.reverse();
}

// Diagonal blocks [b0, b1) of a symmetric block diagonal matrix (the patches),
// the reverse Cuthill-McKee ordering of each block, perm (new to old rows) and
// inv (old to new rows), and the profile of each reordered row, which holds the
// fill of the Gaussian elimination: from its first column, first, to the last
// row whose first column is not after it, last (nondecreasing within the
// block), with the offset pos of the row in the working storage
function massSetup(A) {
    const { nrows, rowptr, col } = A;
    const blocks = [];
    let b0 = 0;
    let reach = 0;
    for (let i = 0; i < nrows; i++) {
        for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
            reach = Math.max(reach, col[k]);
        }
        if (reach <= i) {
            blocks.push([b0, i + 1]);
            b0 = i + 1;
        }
    }
    const perm = new Int32Array(nrows);
    const inv = new Int32Array(nrows);
    for (const [b0, b1] of blocks) {
        rcmOrder(A, b0, b1).forEach((old, k) => {
            perm[b0 + k] = old;
            inv[old] = b0 + k;
        });
    }
    const first = new Int32Array(nrows);
    for (let i = 0; i < nrows; i++) {
        let f = i;
        for (let k = rowptr[perm[i]]; k < rowptr[perm[i]+1]; k++) {
            f = Math.min(f, inv[col[k]]);
        }
        first[i] = f;
    }
    const last = new Int32Array(nrows);
    for (let i = 0; i < nrows; i++) {
        last[i] = i;
    }
    for (let i = 0; i < nrows; i++) {
        last[first[i]] = Math.max(last[first[i]], i);
    }
    for (const [b0, b1] of blocks) {
        for (let i = b0 + 1; i < b1; i++) {
            last[i] = Math.max(last[i], last[i-1]);
        }
    }
    const pos = new Int32Array(nrows + 1);
    for (let i = 0; i < nrows; i++) {
        pos[i+1] = pos[i] + last[i] - first[i] + 1;
    }
    return {
        A, blocks, perm, inv, first, last, pos,
        W: new Float64Array(pos[nrows]), y: new Float64Array(nrows), sets: new WeakMap(),
    };
}

// x = A^{-1} r on the blocks inside the ranges [start, end) (all with ranges
// null), as backslash in MATLAB: Gaussian elimination of every reordered block
// together with the right-hand side, from scratch at every solution, without
// keeping any factor, and back substitution
function massSolve(ms, r, x, ranges = null) {
    const { A, perm, inv, first, last, pos, W, y } = ms;
    let blocks = ms.blocks;
    if (ranges !== null) {
        blocks = ms.sets.get(ranges);
        if (blocks === undefined) {
            blocks = ms.blocks.filter(([b0, b1]) => ranges.some(([s0, s1]) => b0 >= s0 && b1 <= s1));
            ms.sets.set(ranges, blocks);
        }
    }
    for (const [b0, b1] of blocks) {
        // Rows of the block and right-hand side
        W.fill(0, pos[b0], pos[b1]);
        for (let i = b0; i < b1; i++) {
            const Wi = pos[i] - first[i];
            for (let k = A.rowptr[perm[i]]; k < A.rowptr[perm[i]+1]; k++) {
                W[Wi + inv[A.col[k]]] = A.val[k];
            }
            y[i] = r[perm[i]];
        }
        // Elimination of the column k below the diagonal
        for (let k = b0; k < b1; k++) {
            const Wk = pos[k] - first[k];
            const piv = W[Wk + k];
            const lk = last[k];
            for (let i = k + 1; i <= lk; i++) {
                if (first[i] > k) continue;
                const Wi = pos[i] - first[i];
                const a = W[Wi + k];
                if (a === 0) continue;
                const l = a/piv;
                for (let j = k + 1; j <= lk; j++) {
                    W[Wi + j] -= l*W[Wk + j];
                }
                y[i] -= l*y[k];
            }
        }
        // Back substitution
        for (let i = b1 - 1; i >= b0; i--) {
            const Wi = pos[i] - first[i];
            let s = y[i];
            for (let j = i + 1; j <= last[i]; j++) {
                s -= W[Wi + j]*y[j];
            }
            y[i] = s/W[Wi + i];
            x[perm[i]] = y[i];
        }
    }
    return x;
}

// Tensor product Hodge matrices ----------------------------------------------

// Blocks of the Hodge matrix, one per patch and component, with the univariate
// matrices of both directions and their inverses, computed from their LU
// factorizations
function hodgeSetup(info, vals) {
    const ncomp = toArray(info.ncomp);
    const sizes = toArray(info.sizes);
    const blocks = [];
    const patchBlocks = [];
    let iK = 0;
    let pos = 0;
    let offset = 0;
    for (let iptc = 0; iptc < ncomp.length; iptc++) {
        patchBlocks.push([blocks.length, blocks.length + ncomp[iptc]]);
        for (let icomp = 0; icomp < ncomp[iptc]; icomp++) {
            const n = [], K = [], inv = [];
            for (let idim = 0; idim < 2; idim++) {
                const m = sizes[iK++];
                const Kd = vals.subarray(pos, pos + m*m);
                pos += m*m;
                n.push(m);
                K.push(Kd);
                const lu = luFactor(Kd, m);
                const Ki = new Float64Array(m*m);
                for (let j = 0; j < m; j++) {
                    const e = Ki.subarray(m*j, m*(j+1));
                    e[j] = 1;
                    luSolve(lu, e);
                }
                inv.push(Ki);
            }
            blocks.push({ offset, n, K, inv });
            offset += n[0]*n[1];
        }
    }
    const nmax = blocks.reduce((m, b) => Math.max(m, b.n[0]*b.n[1]), 0);
    return { blocks, patchBlocks, size: offset, tmp: new Float64Array(nmax), sets: new WeakMap() };
}

// x = K^{-1} b (inverse = true) or x = K b, block by block: X = A X B', with
// X the coefficients of the block (the first direction runs fastest) and A, B
// the univariate matrices, or their inverses. With a list of patches, only on
// their blocks (the list of blocks is kept for every list of patches)
export function hodge(H, b, x, inverse, patches = null) {
    if (x !== b) {
        x.set(b);
    }
    let blocks = H.blocks;
    if (patches !== null) {
        blocks = H.sets.get(patches);
        if (blocks === undefined) {
            blocks = patches.flatMap((p) => H.blocks.slice(...H.patchBlocks[p]));
            H.sets.set(patches, blocks);
        }
    }
    const Y = H.tmp;
    for (const blk of blocks) {
        const [n1, n2] = blk.n;
        const o = blk.offset;
        const [A, B] = inverse ? blk.inv : blk.K;
        for (let j = 0; j < n2; j++) {
            for (let i = 0; i < n1; i++) {
                let sum = 0;
                for (let k = 0; k < n1; k++) {
                    sum += A[i + n1*k]*x[o + k + n1*j];
                }
                Y[i + n1*j] = sum;
            }
        }
        for (let j = 0; j < n2; j++) {
            for (let i = 0; i < n1; i++) {
                let sum = 0;
                for (let l = 0; l < n2; l++) {
                    sum += Y[i + n1*l]*B[j + n2*l];
                }
                x[o + i + n1*j] = sum;
            }
        }
    }
    return x;
}

// Time loop ------------------------------------------------------------------

// Simulation at rest for a case, with the time step, the weight of the upwind
// penalties (0 for the centered flux, the only one of the locally implicit
// scheme), the amplitude u(t) of the incident mode, the scheme, 'leapfrog' or
// 'li' (locally implicit, with the tolerance cg_tol of the conjugate gradient
// method), and the discretization of the Hodge operators, 'varstar' or 'star'
export function createSim(cs, time_step, upw_alpha, u_signal, scheme = 'leapfrog', hodge = 'varstar', cg_tol = 1e-8) {
    const sim = {
        cs, time_step, upw_alpha, u_signal, scheme, hodge, cg_tol,
        n: 0,
        Dh: new Float64Array(cs.nD),
        Bh: new Float64Array(cs.nB),
        Eh: new Float64Array(cs.nE),
        Hh: new Float64Array(cs.nH),
        // Work vectors
        rD:  new Float64Array(cs.nE),
        rB:  new Float64Array(cs.nH),
        tD:  new Float64Array(cs.nD),
        tE:  new Float64Array(cs.nE),
        tB:  new Float64Array(cs.nB),
        tH:  new Float64Array(cs.nH),
        Hn:  new Float64Array(cs.nH),
        KD:  new Float64Array(cs.nE),
        KB:  new Float64Array(cs.nH),
        // Histories: time, amplitudes on the ports and energy
        t:       [0],
        c_entry: [0],
        c_exit:  [0],
        energy:  [0],
        iter_cg: 0,
    };
    if (scheme === 'li') {
        liSetup(sim);
    }
    return sim;
}

// One step of the scheme of the simulation
export function step(sim) {
    if (sim.hodge === 'star') {
        if (sim.li) {
            stepLIStar(sim);
        } else {
            stepLeapfrogStar(sim);
        }
    } else if (sim.li) {
        stepLI(sim);
    } else {
        stepLeapfrog(sim);
    }
}

// One step of the leapfrog scheme, as in the time loop of the MATLAB solver
function stepLeapfrog(sim) {
    const { cs, time_step: dt, upw_alpha: alpha } = sim;
    const { Dh, Bh, Eh, Hh, rD, rB, tD, tE, tB, tH, Hn } = sim;
    const n = sim.n + 1;

    // rhs_D = -(AH*H + (BE + BE_ports)*E - src)
    const u = sim.u_signal((n - 0.5)*dt);
    csrMul(cs.AH, Hh, rD, -1);
    csrMul(cs.BE_ports, Eh, rD, -1, true);
    if (alpha !== 0) {
        csrMul(cs.BE, Eh, rD, -alpha, true);
    }
    for (let i = 0; i < cs.nE; i++) {
        rD[i] += u*cs.b[i];
    }

    // D = D + dt*(D0_dual*H + K1_dual \ rhs_D),  E = K1_primal \ (M1_dual*D)
    hodge(cs.K1_dual, rD, rD, true);
    csrMul(cs.D0_dual, Hh, tD);
    for (let i = 0; i < cs.nD; i++) {
        Dh[i] += dt*(tD[i] + rD[i]);
    }
    csrMul(cs.M1_dual, Dh, tE);
    hodge(cs.K1_primal, tE, Eh, true);

    // rhs_B = AE*E - BH*H,  B = B + dt*(K2_primal \ rhs_B - D1_primal*E)
    csrMul(cs.AE, Eh, rB);
    if (alpha !== 0) {
        csrMul(cs.BH, Hh, rB, -alpha, true);
    }
    hodge(cs.K2_primal, rB, rB, true);
    csrMul(cs.D1_primal, Eh, tB);
    for (let i = 0; i < cs.nB; i++) {
        Bh[i] += dt*(rB[i] - tB[i]);
    }

    // H = K0_dual \ (M2_primal*B)
    csrMul(cs.M2_primal, Bh, tH);
    hodge(cs.K0_dual, tH, Hn, true);

    // Energy, with H at the previous half step, and amplitudes on the ports
    hodge(cs.K1_dual, Dh, tE, false);
    const eE = dot(Eh, tE);
    hodge(cs.K2_primal, Bh, tH, false);
    const eH = dot(Hh, tH);


    Hh.set(Hn);
    sim.n = n;
    sim.t.push(n*dt);
    sim.c_entry.push(dot(cs.g_entry, Eh));
    sim.c_exit.push(dot(cs.g_exit, Eh));
    sim.energy.push(0.5*(eE + eH));
}

// One step of the leapfrog star scheme, as in the time loop of
// solver_waveguide_transient_mp_2D_star, with KD = M1_primal*E and KB = M0_dual*H
function stepLeapfrogStar(sim) {
    const { cs, time_step: dt, upw_alpha: alpha } = sim;
    const { Eh, Hh, KD, KB, rD, rB } = sim;
    const n = sim.n + 1;

    // KD = KD + dt*(AH*H - (BE + BE_ports)*E + src),  E = M1_primal \ KD
    const u = sim.u_signal((n - 0.5)*dt);
    csrMul(cs.star_AH, Hh, rD);
    csrMul(cs.BE_ports, Eh, rD, -1, true);
    if (alpha !== 0) {
        csrMul(cs.BE, Eh, rD, -alpha, true);
    }
    for (let i = 0; i < cs.nE; i++) {
        KD[i] += dt*(rD[i] + u*cs.b[i]);
    }
    massSolve(cs.M1, KD, Eh);

    // KB = KB + dt*(AE*E - BH*H),  H = M0_dual \ KB, and the energy with H at
    // the previous half step
    csrMul(cs.star_AE, Eh, rB);
    if (alpha !== 0) {
        csrMul(cs.BH, Hh, rB, -alpha, true);
    }
    for (let i = 0; i < cs.nH; i++) {
        KB[i] += dt*rB[i];
    }
    const energy = 0.5*(dot(Eh, KD) + dot(Hh, KB));
    massSolve(cs.M0, KB, Hh);

    sim.n = n;
    sim.t.push(n*dt);
    sim.c_entry.push(dot(cs.g_entry, Eh));
    sim.c_exit.push(dot(cs.g_exit, Eh));
    sim.energy.push(energy);
}

// Locally implicit scheme ----------------------------------------------------

// Ranges [start, end) of the dofs of D (and E) and of B (and H) of a set of patches
function patchSet(cs, patches) {
    const pd = cs.patchDofs;
    return {
        patches,
        rD: patches.map((p) => [pd.D[p], pd.D[p+1]]),
        rB: patches.map((p) => [pd.B[p], pd.B[p+1]]),
    };
}

function forRanges(ranges, f) {
    for (const [r0, r1] of ranges) {
        for (let i = r0; i < r1; i++) {
            f(i);
        }
    }
}

// Data of the locally implicit step, as li_setup_2D_varstar and
// li_setup_2D_star: the explicit, neighbour and implicit patches and the masks
// of the dofs of the implicit patches. The locally implicit scheme only has
// the centered flux
function liSetup(sim) {
    const { cs, upw_alpha: alpha } = sim;
    if (alpha !== 0) {
        throw new Error('liSetup: the locally implicit scheme only has the centered flux');
    }
    const li = {
        all: patchSet(cs, cs.vis.map((_, p) => p)),
        ex:  patchSet(cs, cs.part.explicit),
        nb:  patchSet(cs, cs.part.neighbours),
        im:  patchSet(cs, cs.part.implicit),
        maskD: new Uint8Array(cs.nD),
        maskB: new Uint8Array(cs.nB),
        tol: sim.cg_tol,
    };
    forRanges(li.im.rD, (i) => { li.maskD[i] = 1; });
    forRanges(li.im.rB, (i) => { li.maskB[i] = 1; });
    const vD = () => new Float64Array(cs.nD);
    const vB = () => new Float64Array(cs.nB);
    sim.li = li;
    sim.D_old = vD();
    sim.E_half = vD();
    sim.H_mid = vB();
    sim.w = {
        t1: vD(), t2: vB(), Hx: vB(), Hp: vB(), rhs: vD(), Dm: vD(), Bm: vB(),
        cd: vD(), cr: vB(), ze: vD(), zv: vB(), zh: vB(), zc: vD(), zu: vB(), zb: vD(),
        z: vD(), r: vD(), p: vD(), Zp: vD(), q: vD(), sE: vD(), sH: vB(), sx: vB(),
    };
}

// E = K1_primal^{-1} M1_dual D on a set of patches
function Ki(sim, set, D, out) {
    csrRows(sim.cs.M1_dual, D, out, set.rD);
    hodge(sim.cs.K1_primal, out, out, true, set.patches);
}

// H = K0_dual^{-1} M2_primal B on a set of patches
function Hi(sim, set, B, out) {
    csrRows(sim.cs.M2_primal, B, out, set.rB);
    hodge(sim.cs.K0_dual, out, out, true, set.patches);
}

// Curl of Ampere's law on a set of patches, D0_dual H + K1_dual^{-1} (u b - AH H - BE_ports E)
function Cd(sim, set, H, E, u, out) {
    const { cs } = sim;
    const tmp = sim.w.cd;
    csrRows(cs.AH, H, tmp, set.rD, -1);
    csrRows(cs.BE_ports, E, tmp, set.rD, -1, true);
    forRanges(set.rD, (i) => { tmp[i] += u*cs.b[i]; });
    hodge(cs.K1_dual, tmp, tmp, true, set.patches);
    csrRows(cs.D0_dual, H, out, set.rD);
    forRanges(set.rD, (i) => { out[i] += tmp[i]; });
}

// Curl of Faraday's law on a set of patches, D1_primal E - K2_primal^{-1} AE E
function Cr(sim, set, E, out) {
    const { cs } = sim;
    const tmp = sim.w.cr;
    csrRows(cs.AE, E, tmp, set.rB);
    hodge(cs.K2_primal, tmp, tmp, true, set.patches);
    csrRows(cs.D1_primal, E, out, set.rB);
    forRanges(set.rB, (i) => { out[i] -= tmp[i]; });
}

// y = Z x = x + (tau^2/4) Cd_ii Hi Cr_ii Ki x
function zProduct(sim, x, y) {
    const { cs, li, time_step: dt } = sim;
    const { ze, zv, zh, zc, zu, zb } = sim.w;
    const im = li.im;
    Ki(sim, im, x, ze);
    csrRows(cs.AE, ze, zu, im.rB, 1, false, li.maskD);
    hodge(cs.K2_primal, zu, zu, true, im.patches);
    csrRows(cs.D1_primal, ze, zv, im.rB);
    forRanges(im.rB, (i) => { zv[i] -= zu[i]; });
    Hi(sim, im, zv, zh);
    csrRows(cs.AH, zh, zb, im.rD, -0.25*dt*dt, false, li.maskB);
    hodge(cs.K1_dual, zb, zb, true, im.patches);
    csrRows(cs.D0_dual, zh, zc, im.rD);
    forRanges(im.rD, (i) => { y[i] = x[i] + 0.25*dt*dt*zc[i] + zb[i]; });
}

// Conjugate gradient method for Z x = w in the inner product of M1_dual, on the
// implicit patches, as cg_inner of li_step_2D_varstar: it stops when the
// Euclidean norm of the residual is below tol times that of w
function cgInner(sim, w, x) {
    const { cs, li } = sim;
    const { z, r, p, Zp, q } = sim.w;
    const rD = li.im.rD;
    const dotR = (a, b) => {
        let s = 0;
        forRanges(rD, (i) => { s += a[i]*b[i]; });
        return s;
    };
    zProduct(sim, x, Zp);
    forRanges(rD, (i) => {
        z[i] = w[i] - Zp[i];
        p[i] = 0;
    });
    csrRows(cs.M1_dual, z, r, rD);
    const nw = Math.sqrt(dotR(w, w));
    let oldtau = 1;
    let iter = 0;
    while (Math.sqrt(dotR(z, z)) > li.tol*nw && iter < 10000) {
        const tau = dotR(z, r);
        const beta = tau/oldtau;
        oldtau = tau;
        forRanges(rD, (i) => { p[i] = z[i] + beta*p[i]; });
        zProduct(sim, p, Zp);
        csrRows(cs.M1_dual, Zp, q, rD);
        const alpha = tau/dotR(p, q);
        forRanges(rD, (i) => {
            x[i] += alpha*p[i];
            z[i] -= alpha*Zp[i];
            r[i] -= alpha*q[i];
        });
        iter++;
    }
    return iter;
}

// One step of the locally implicit scheme, as li_step_2D_varstar
function stepLI(sim) {
    const { cs, li, time_step: dt } = sim;
    const { Dh: D, Bh: B, Eh: E, Hh: H, D_old, E_half, H_mid, w } = sim;
    const n = sim.n + 1;
    const u = sim.u_signal((n - 0.5)*dt);
    const { ex, nb, im } = li;

    // Neighbours: E_e at the half step, E_e zero in the other patches
    E_half.fill(0);
    if (nb.patches.length > 0) {
        Cd(sim, nb, H, E, u, w.t1);
        forRanges(nb.rD, (i) => { w.t1[i] = D[i] + 0.5*dt*w.t1[i]; });
        Ki(sim, nb, w.t1, E_half);
    }

    // Implicit patches: H_i predicted with E_e^{n+1/2}, system of D_i_mid, and B_i
    // at the integer step
    H_mid.set(H);
    if (im.patches.length > 0) {
        Cr(sim, im, E_half, w.t2);
        forRanges(im.rB, (i) => { w.t2[i] = B[i] - 0.5*dt*w.t2[i]; });
        w.Hp.set(H);
        Hi(sim, im, w.t2, w.Hp);
        Cd(sim, im, w.Hp, E_half, u, w.rhs);
        forRanges(im.rD, (i) => {
            w.rhs[i] = D[i] + 0.5*dt*w.rhs[i];
            w.Dm[i] = 1.5*D[i] - 0.5*D_old[i];
        });
        sim.iter_cg += cgInner(sim, w.rhs, w.Dm);
        Ki(sim, im, w.Dm, E_half);
        Cr(sim, im, E_half, w.t2);
        forRanges(im.rB, (i) => { w.Bm[i] = B[i] - 0.5*dt*w.t2[i]; });
        Hi(sim, im, w.Bm, H_mid);
        forRanges(im.rB, (i) => { B[i] = 2*w.Bm[i] - B[i]; });
        Hi(sim, im, B, H);
    }

    // Explicit patches: D_e at the integer step. Implicit patches: D_i from D_i_mid.
    // Then E from D, and B_e and H_e at the next half step
    D_old.set(D);
    Cd(sim, ex, H_mid, E, u, w.t1);
    forRanges(ex.rD, (i) => { D[i] += dt*w.t1[i]; });
    forRanges(im.rD, (i) => { D[i] = 2*w.Dm[i] - D[i]; });
    Ki(sim, li.all, D, E);
    Cr(sim, ex, E, w.t2);
    forRanges(ex.rB, (i) => { B[i] -= dt*w.t2[i]; });
    Hi(sim, ex, B, H);

    // Energy 0.5*(D'*M1_dual*D + B'*M2_primal*B) and amplitudes on the ports
    csrMul(cs.M1_dual, D, sim.tD);
    csrMul(cs.M2_primal, B, sim.tB);
    const energy = 0.5*(dot(D, sim.tD) + dot(B, sim.tB));

    sim.n = n;
    sim.t.push(n*dt);
    sim.c_entry.push(dot(cs.g_entry, E));
    sim.c_exit.push(dot(cs.g_exit, E));
    sim.energy.push(energy);
}

// Locally implicit star scheme ----------------------------------------------

// x = M^{-1} r on a set of patches, with M = M1_primal (E) or M0_dual (H)
function solveE(sim, set, r, x) {
    massSolve(sim.cs.M1, r, x, set.rD);
}

function solveH(sim, set, r, x) {
    massSolve(sim.cs.M0, r, x, set.rB);
}

// y = Z x = M x - (tau^2/4) AH_ii M_H^{-1} AE_ii x, on the implicit patches
function zProductStar(sim, x, y) {
    const { cs, li, time_step: dt } = sim;
    const { sH, sx } = sim.w;
    const im = li.im;
    csrRows(cs.star_AE, x, sH, im.rB, 1, false, li.maskD);
    solveH(sim, im, sH, sx);
    csrRows(cs.star_AH, sx, y, im.rD, -0.25*dt*dt, false, li.maskB);
    csrRows(cs.star_M1_primal, x, y, im.rD, 1, true);
}

// Conjugate gradient method for Z x = w on the implicit patches, with M as
// preconditioner, as pcg_cols of li_step_2D_star: it stops when the Euclidean
// norm of the residual is below tol times that of w
function cgStar(sim, w, x) {
    const { li } = sim;
    const { z, r, p, Zp } = sim.w;
    const rD = li.im.rD;
    const dotR = (a, b) => {
        let s = 0;
        forRanges(rD, (i) => { s += a[i]*b[i]; });
        return s;
    };
    zProductStar(sim, x, Zp);
    forRanges(rD, (i) => {
        r[i] = w[i] - Zp[i];
        p[i] = 0;
    });
    const nw = Math.sqrt(dotR(w, w));
    let oldrho = 1;
    let iter = 0;
    while (Math.sqrt(dotR(r, r)) > li.tol*nw && iter < 10000) {
        solveE(sim, li.im, r, z);
        const rho = dotR(r, z);
        const beta = rho/oldrho;
        oldrho = rho;
        forRanges(rD, (i) => { p[i] = z[i] + beta*p[i]; });
        zProductStar(sim, p, Zp);
        const alpha = rho/dotR(p, Zp);
        forRanges(rD, (i) => {
            x[i] += alpha*p[i];
            r[i] -= alpha*Zp[i];
        });
        iter++;
    }
    return iter;
}

// Right-hand side AH H - BE_ports E + u b on a set of patches
function rhsE(sim, set, H, E, u, out) {
    const { cs } = sim;
    csrRows(cs.star_AH, H, out, set.rD);
    csrRows(cs.BE_ports, E, out, set.rD, -1, true);
    forRanges(set.rD, (i) => { out[i] += u*cs.b[i]; });
}

// One step of the locally implicit star scheme, as li_step_2D_star
function stepLIStar(sim) {
    const { cs, li, time_step: dt } = sim;
    const { Eh: E, Hh: H, w } = sim;
    const E_old = sim.D_old;
    const E_half = sim.E_half;
    const H_mid = sim.H_mid;
    const n = sim.n + 1;
    const u = sim.u_signal((n - 0.5)*dt);
    const { ex, nb, im } = li;

    // Neighbours: E_e at the half step, E_e zero in the other patches
    E_half.fill(0);
    if (nb.patches.length > 0) {
        rhsE(sim, nb, H, E, u, w.t1);
        solveE(sim, nb, w.t1, w.sE);
        forRanges(nb.rD, (i) => { E_half[i] = E[i] + 0.5*dt*w.sE[i]; });
    }

    // Implicit patches: H_i predicted with E_e^{n+1/2}, system of E_i_mid, and H_i
    // at the integer step
    H_mid.set(H);
    if (im.patches.length > 0) {
        csrRows(cs.star_AE, E_half, w.t2, im.rB);
        solveH(sim, im, w.t2, w.Hp);
        w.Hx.set(H);
        forRanges(im.rB, (i) => { w.Hx[i] = H[i] + 0.5*dt*w.Hp[i]; });
        rhsE(sim, im, w.Hx, E, u, w.rhs);
        csrRows(cs.star_M1_primal, E, w.t1, im.rD);
        forRanges(im.rD, (i) => {
            w.rhs[i] = w.t1[i] + 0.5*dt*w.rhs[i];
            w.Dm[i] = 1.5*E[i] - 0.5*E_old[i];
        });
        sim.iter_cg += cgStar(sim, w.rhs, w.Dm);
        forRanges(im.rD, (i) => { E_half[i] = w.Dm[i]; });
        csrRows(cs.star_AE, E_half, w.t2, im.rB);
        solveH(sim, im, w.t2, w.Hp);
        forRanges(im.rB, (i) => {
            const Hn = H[i] + dt*w.Hp[i];
            H_mid[i] = 0.5*(H[i] + Hn);
            H[i] = Hn;
        });
    }

    // Explicit patches: E_e at the integer step. Implicit patches: E_i from E_i_mid.
    // Then H_e at the next half step
    E_old.set(E);
    rhsE(sim, ex, H_mid, E, u, w.t1);
    solveE(sim, ex, w.t1, w.sE);
    forRanges(ex.rD, (i) => { E[i] += dt*w.sE[i]; });
    forRanges(im.rD, (i) => { E[i] = 2*w.Dm[i] - E[i]; });
    csrRows(cs.star_AE, E, w.t2, ex.rB);
    solveH(sim, ex, w.t2, w.Hp);
    forRanges(ex.rB, (i) => { H[i] += dt*w.Hp[i]; });

    // Energy 0.5*(E'*M1_primal*E + H'*M0_dual*H) and amplitudes on the ports
    csrMul(cs.star_M1_primal, E, sim.KD);
    csrMul(cs.star_M0_dual, H, sim.KB);
    const energy = 0.5*(dot(E, sim.KD) + dot(H, sim.KB));

    sim.n = n;
    sim.t.push(n*dt);
    sim.c_entry.push(dot(cs.g_entry, E));
    sim.c_exit.push(dot(cs.g_exit, E));
    sim.energy.push(energy);
}

// Largest stable time step for a weight of the upwind penalties, interpolated
// in the table computed in MATLAB (max_time_step_<hodge>, or
// max_time_step_li_<hodge>), or that of the locally implicit scheme, which only
// has the centered flux
export function stableStep(meta, alpha, scheme = 'leapfrog', hodge = 'varstar') {
    const suffix = hodge === 'star' ? '_star' : '';
    if (scheme === 'li') {
        return toArray(meta['dt_max_li' + suffix])[0];
    }
    const a  = toArray(meta.upw_alpha);
    const dt = toArray(meta['dt_max' + suffix]);
    if (alpha <= a[0]) {
        return dt[0];
    }
    for (let k = 1; k < a.length; k++) {
        if (alpha <= a[k]) {
            const s = (alpha - a[k-1])/(a[k] - a[k-1]);
            return (1 - s)*dt[k-1] + s*dt[k];
        }
    }
    return dt[dt.length - 1];
}

// Fields on the visualization grid ------------------------------------------

// Values of H, or of |E|, at the points of the grid of each patch
export function evalFields(cs, sim, field, out) {
    let E_full = null;
    if (field === 'E') {
        E_full = sim.E_full || (sim.E_full = new Float64Array(cs.nE_full));
        const idx = cs.int_dofs_Xh1_primal;
        for (let i = 0; i < idx.length; i++) {
            E_full[idx[i]] = sim.Eh[i];
        }
    }
    cs.vis.forEach((v, iptc) => {
        const [mu, mv] = v.npts;
        const res = out[iptc];
        if (field === 'H') {
            tensorEval(v.H, sim.Hh, mu, mv, res, false);
        } else {
            const e1 = v.e1 || (v.e1 = new Float64Array(mu*mv));
            const e2 = v.e2 || (v.e2 = new Float64Array(mu*mv));
            tensorEval(v.E1, E_full, mu, mv, e1, false);
            tensorEval(v.E2, E_full, mu, mv, e2, false);
            const J = v.jac_inv_t;
            for (let k = 0; k < mu*mv; k++) {
                const ex = J[4*k]*e1[k] + J[4*k+2]*e2[k];
                const ey = J[4*k+1]*e1[k] + J[4*k+3]*e2[k];
                res[k] = Math.sqrt(ex*ex + ey*ey);
            }
        }
    });
}

// res(i, j) = sum_a sum_b Bu(i, a) C(a, b) Bv(j, b), with C the coefficients of
// the patch (first direction fastest) and the result by columns (i fastest)
function tensorEval(sp, coefs, mu, mv, res) {
    const [nu, nv] = sp.n;
    const { Bu, Bv, offset } = sp;
    const T = sp.T || (sp.T = new Float64Array(mu*nv));
    for (let b = 0; b < nv; b++) {
        for (let i = 0; i < mu; i++) {
            let s = 0;
            for (let a = 0; a < nu; a++) {
                s += Bu[i + mu*a]*coefs[offset + a + nu*b];
            }
            T[i + mu*b] = s;
        }
    }
    for (let j = 0; j < mv; j++) {
        for (let i = 0; i < mu; i++) {
            let s = 0;
            for (let b = 0; b < nv; b++) {
                s += T[i + mu*b]*Bv[j + mv*b];
            }
            res[i + mu*j] = s;
        }
    }
}
