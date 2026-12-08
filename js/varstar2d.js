// Leapfrog and locally implicit DG schemes with the varstar discretization of
// the Hodge operators for 2D waveguides: the time loops of
// solver_waveguide_transient_mp_2D_varstar and solver_waveguide_li_mp_2D_varstar
// (matlab/solvers), with the matrices of each case assembled in MATLAB and
// written by write_web_case (matlab/utils).
//
// E is a primal 1-form, H a dual 0-form, D a dual 1-form and B a primal 2-form.
// E and D are at integer times, H and B are staggered by half a time step (in
// the locally implicit scheme, only in the explicit patches).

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

    // Sparse matrices in CSR format
    for (const name of Object.keys(header.sparse)) {
        const s = header.sparse[name];
        cs[name] = {
            nrows:  s.nrows,
            ncols:  s.ncols,
            rowptr: arrays[name + '.rowptr'],
            col:    arrays[name + '.col'],
            val:    arrays[name + '.val'],
        };
    }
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
    const response = await fetch(url);
    if (!response.ok) {
        throw new Error('loadCase: ' + url + ' ' + response.status);
    }
    return parseCase(await response.arrayBuffer());
}

function toArray(x) {
    return Array.isArray(x) ? x : [x];
}

// Sparse and dense linear algebra --------------------------------------------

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
// penalties (0 for the centered flux), the amplitude u(t) of the incident mode
// and the scheme, 'leapfrog' or 'li' (locally implicit, with the tolerance
// cg_tol of the conjugate gradient method)
export function createSim(cs, time_step, upw_alpha, u_signal, scheme = 'leapfrog', cg_tol = 1e-8) {
    const sim = {
        cs, time_step, upw_alpha, u_signal, scheme, cg_tol,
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
    if (sim.li) {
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

// Data of the locally implicit step, as li_setup_2D_varstar: the explicit,
// neighbour and implicit patches, the masks of the dofs of the implicit
// patches, and the Woodbury formula for R = I + (tau/2) K2_primal^{-1} BH_ii Hi,
// with the matrix W C^{-1}
function liSetup(sim) {
    const { cs, time_step: dt, upw_alpha: alpha } = sim;
    const li = {
        all: patchSet(cs, cs.vis.map((_, p) => p)),
        ex:  patchSet(cs, cs.part.explicit),
        nb:  patchSet(cs, cs.part.neighbours),
        im:  patchSet(cs, cs.part.implicit),
        maskD: new Uint8Array(cs.nD),
        maskB: new Uint8Array(cs.nB),
        tol: sim.cg_tol,
        R: null,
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
        rh: vB(), rg: vB(), z: vD(), r: vD(), p: vD(), Zp: vD(), q: vD(),
    };

    // Dofs of H with penalty inside the implicit patches, W = BH(idx, idx), T =
    // P Hi K2_primal^{-1} P' and the capacitance matrix C = I + (tau/2) T W
    if (alpha === 0) {
        return;
    }
    const BH = cs.BH;
    const idx = [];
    forRanges(li.im.rB, (i) => {
        for (let k = BH.rowptr[i]; k < BH.rowptr[i+1]; k++) {
            if (li.maskB[BH.col[k]] && BH.val[k] !== 0) {
                idx.push(i);
                break;
            }
        }
    });
    const m = idx.length;
    if (m === 0) {
        return;
    }
    const pos = new Map(idx.map((i, a) => [i, a]));
    const W = new Float64Array(m*m);
    idx.forEach((i, a) => {
        for (let k = BH.rowptr[i]; k < BH.rowptr[i+1]; k++) {
            const b = pos.get(BH.col[k]);
            if (b !== undefined) {
                W[a + m*b] += alpha*BH.val[k];
            }
        }
    });
    const T = new Float64Array(m*m);
    const e = vB(), h = vB();
    for (let j = 0; j < m; j++) {
        e.fill(0);
        e[idx[j]] = 1;
        hodge(cs.K2_primal, e, e, true, li.im.patches);
        Hi(sim, li.im, e, h);
        for (let a = 0; a < m; a++) {
            T[a + m*j] = h[idx[a]];
        }
    }
    const C = new Float64Array(m*m);
    for (let j = 0; j < m; j++) {
        for (let a = 0; a < m; a++) {
            let sum = 0;
            for (let b = 0; b < m; b++) {
                sum += T[a + m*b]*W[b + m*j];
            }
            C[a + m*j] = (a === j ? 1 : 0) + 0.5*dt*sum;
        }
    }
    // G = W C^{-1}, by columns, with the LU factorization of C
    const lu = luFactor(C, m);
    const Ci = new Float64Array(m*m);
    for (let j = 0; j < m; j++) {
        const e = Ci.subarray(m*j, m*(j+1));
        e[j] = 1;
        luSolve(lu, e);
    }
    const G = new Float64Array(m*m);
    for (let j = 0; j < m; j++) {
        for (let a = 0; a < m; a++) {
            let sum = 0;
            for (let b = 0; b < m; b++) {
                sum += W[a + m*b]*Ci[b + m*j];
            }
            G[a + m*j] = sum;
        }
    }
    li.R = { idx, G, s: new Float64Array(m) };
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

// Curl of Ampere's law on a set of patches, D0_dual H + K1_dual^{-1} (u b - AH H - BE E)
function Cd(sim, set, H, E, u, out) {
    const { cs, upw_alpha: alpha } = sim;
    const tmp = sim.w.cd;
    csrRows(cs.AH, H, tmp, set.rD, -1);
    csrRows(cs.BE_ports, E, tmp, set.rD, -1, true);
    if (alpha !== 0) {
        csrRows(cs.BE, E, tmp, set.rD, -alpha, true);
    }
    forRanges(set.rD, (i) => { tmp[i] += u*cs.b[i]; });
    hodge(cs.K1_dual, tmp, tmp, true, set.patches);
    csrRows(cs.D0_dual, H, out, set.rD);
    forRanges(set.rD, (i) => { out[i] += tmp[i]; });
}

// Curl of Faraday's law on a set of patches, D1_primal E - K2_primal^{-1} (AE E - BH H)
function Cr(sim, set, E, H, out) {
    const { cs, upw_alpha: alpha } = sim;
    const tmp = sim.w.cr;
    csrRows(cs.AE, E, tmp, set.rB);
    if (alpha !== 0) {
        csrRows(cs.BH, H, tmp, set.rB, -alpha, true);
    }
    hodge(cs.K2_primal, tmp, tmp, true, set.patches);
    csrRows(cs.D1_primal, E, out, set.rB);
    forRanges(set.rB, (i) => { out[i] -= tmp[i]; });
}

// y = R^{-1} y in place, with the Woodbury formula
function rInv(sim, y) {
    const { li, cs } = sim;
    const R = li.R;
    if (R === null) {
        return;
    }
    const { rh, rg } = sim.w;
    const m = R.idx.length;
    Hi(sim, li.im, y, rh);
    for (let a = 0; a < m; a++) {
        R.s[a] = rh[R.idx[a]];
    }
    forRanges(li.im.rB, (i) => { rg[i] = 0; });
    for (let a = 0; a < m; a++) {
        let sum = 0;
        for (let b = 0; b < m; b++) {
            sum += R.G[a + m*b]*R.s[b];
        }
        rg[R.idx[a]] = sum;
    }
    hodge(cs.K2_primal, rg, rg, true, li.im.patches);
    forRanges(li.im.rB, (i) => { y[i] -= 0.5*sim.time_step*rg[i]; });
}

// y = Z x = x + (tau/2) K1_dual^{-1} BE_ii Ki x + (tau^2/4) Cd_ii Hi R^{-1} Cr_ii Ki x
function zProduct(sim, x, y) {
    const { cs, li, time_step: dt, upw_alpha: alpha } = sim;
    const { ze, zv, zh, zc, zu, zb } = sim.w;
    const im = li.im;
    Ki(sim, im, x, ze);
    csrRows(cs.AE, ze, zu, im.rB, 1, false, li.maskD);
    hodge(cs.K2_primal, zu, zu, true, im.patches);
    csrRows(cs.D1_primal, ze, zv, im.rB);
    forRanges(im.rB, (i) => { zv[i] -= zu[i]; });
    rInv(sim, zv);
    Hi(sim, im, zv, zh);
    // Both terms with K1_dual^{-1} at once: K1_dual^{-1} ((tau/2) BE_ii e - (tau^2/4) AH_ii h)
    csrRows(cs.BE_ports, ze, zb, im.rD, 0.5*dt, false, li.maskD);
    if (alpha !== 0) {
        csrRows(cs.BE, ze, zb, im.rD, 0.5*dt*alpha, true, li.maskD);
    }
    csrRows(cs.AH, zh, zb, im.rD, -0.25*dt*dt, true, li.maskB);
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
        w.Hx.set(H);
        forRanges(im.rB, (i) => { w.Hx[i] = 0; });
        Cr(sim, im, E_half, w.Hx, w.t2);
        forRanges(im.rB, (i) => { w.t2[i] = B[i] - 0.5*dt*w.t2[i]; });
        rInv(sim, w.t2);
        w.Hp.set(w.Hx);
        Hi(sim, im, w.t2, w.Hp);
        Cd(sim, im, w.Hp, E_half, u, w.rhs);
        forRanges(im.rD, (i) => {
            w.rhs[i] = D[i] + 0.5*dt*w.rhs[i];
            w.Dm[i] = 1.5*D[i] - 0.5*D_old[i];
        });
        sim.iter_cg += cgInner(sim, w.rhs, w.Dm);
        Ki(sim, im, w.Dm, E_half);
        Cr(sim, im, E_half, w.Hx, w.t2);
        forRanges(im.rB, (i) => { w.Bm[i] = B[i] - 0.5*dt*w.t2[i]; });
        rInv(sim, w.Bm);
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
    Cr(sim, ex, E, H_mid, w.t2);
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

// Largest stable time step for a weight of the upwind penalties, interpolated
// in the table computed in MATLAB (max_time_step_varstar, or
// max_time_step_li_varstar for the locally implicit scheme)
export function stableStep(meta, alpha, scheme = 'leapfrog') {
    const a  = toArray(meta.upw_alpha);
    const dt = toArray(scheme === 'li' ? meta.dt_max_li : meta.dt_max);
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
